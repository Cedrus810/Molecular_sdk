//! NetCDF-3 header: classic, 64-bit offset, and 64-bit data files.

use std::io::Read;

use mol_core::{Diagnostic, DiagnosticCode, MolError, MolResult};

use crate::trajectory::io_error;

const TAG_DIMENSIONS: u64 = 10;
const TAG_VARIABLES: u64 = 11;
const TAG_ATTRIBUTES: u64 = 12;
const READ_CHUNK_BYTES: usize = 1 << 16;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Type {
    Text,
    Float,
    Double,
    /// Anything else, with its size in bytes.
    Other(u64),
}

impl Type {
    pub(super) fn size(self) -> u64 {
        match self {
            Self::Text => 1,
            Self::Float => 4,
            Self::Double => 8,
            Self::Other(size) => size,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub(super) enum Attribute {
    Text(String),
    Number(f64),
    Other,
}

pub(super) type Attributes = Vec<(String, Attribute)>;

#[derive(Debug, Clone)]
pub(super) struct Dimension {
    /// `None` for the record dimension.
    pub length: Option<u64>,
}

#[derive(Debug, Clone)]
pub(super) struct Variable {
    pub name: String,
    /// Indexes into [`Header::dimensions`].
    pub dimensions: Vec<usize>,
    pub attributes: Attributes,
    pub kind: Type,
    pub begin: u64,
}

#[derive(Debug, Clone)]
pub(super) struct Header {
    /// `None` when the writer did not know the count.
    pub records: Option<u64>,
    pub dimensions: Vec<Dimension>,
    pub attributes: Attributes,
    pub variables: Vec<Variable>,
}

pub(super) fn text<'a>(attributes: &'a Attributes, name: &str) -> Option<&'a str> {
    attributes.iter().find_map(|(key, value)| match value {
        Attribute::Text(text) if key == name => Some(text.as_str()),
        _ => None,
    })
}

pub(super) fn number(attributes: &Attributes, name: &str) -> Option<f64> {
    attributes.iter().find_map(|(key, value)| match value {
        Attribute::Number(number) if key == name => Some(*number),
        _ => None,
    })
}

impl Header {
    pub(super) fn is_record(&self, variable: &Variable) -> bool {
        variable
            .dimensions
            .first()
            .is_some_and(|index| self.dimensions[*index].length.is_none())
    }

    /// Size of a variable, or of one record of it, without padding.
    pub(super) fn slice_bytes(&self, variable: &Variable) -> Option<u64> {
        variable
            .dimensions
            .iter()
            .filter_map(|index| self.dimensions[*index].length)
            .try_fold(variable.kind.size(), u64::checked_mul)
    }

    /// Position of the first record.
    pub(super) fn records_begin(&self) -> Option<u64> {
        self.variables
            .iter()
            .filter(|variable| self.is_record(variable))
            .map(|variable| variable.begin)
            .min()
    }

    /// Distance between consecutive records.
    pub(super) fn record_bytes(&self) -> Option<u64> {
        let sizes = self
            .variables
            .iter()
            .filter(|variable| self.is_record(variable))
            .map(|variable| self.slice_bytes(variable))
            .collect::<Option<Vec<_>>>()?;
        match sizes[..] {
            // A single record variable is stored without padding.
            [size] => Some(size),
            _ => sizes.into_iter().try_fold(0_u64, |total, size| {
                total.checked_add(size.checked_next_multiple_of(4)?)
            }),
        }
    }
}

pub(super) struct HeaderReader<R> {
    reader: R,
    /// 64-bit data files store counts as 64-bit integers.
    wide_counts: bool,
    wide_offsets: bool,
    offset: u64,
}

impl<R: Read> HeaderReader<R> {
    pub(super) fn new(reader: R) -> Self {
        Self {
            reader,
            wide_counts: false,
            wide_offsets: false,
            offset: 0,
        }
    }

    /// Reads the header and returns it with its length in bytes.
    pub(super) fn read(mut self) -> MolResult<(Header, u64)> {
        let magic = self.bytes(4)?;
        match magic[..] {
            [b'C', b'D', b'F', 1] => {}
            [b'C', b'D', b'F', 2] => self.wide_offsets = true,
            [b'C', b'D', b'F', 5] => {
                self.wide_offsets = true;
                self.wide_counts = true;
            }
            _ => return Err(self.invalid("not a NetCDF-3 file")),
        }
        let records = self.count()?;
        let unknown = if self.wide_counts {
            u64::MAX
        } else {
            u64::from(u32::MAX)
        };
        let dimensions = self.list(TAG_DIMENSIONS, "dimension", |reader| {
            reader.name()?;
            let length = reader.count()?;
            Ok(Dimension {
                length: (length != 0).then_some(length),
            })
        })?;
        let attributes = self.attributes()?;
        let dimension_count = dimensions.len();
        let variables = self.list(TAG_VARIABLES, "variable", |reader| {
            let name = reader.name()?;
            let rank = reader.count()?;
            let mut indexes = Vec::new();
            for position in 0..rank {
                let index = reader.count()?;
                let index = usize::try_from(index)
                    .ok()
                    .filter(|index| *index < dimension_count)
                    .ok_or_else(|| reader.invalid("NetCDF dimension index is out of range"))?;
                if position > 0 && dimensions[index].length.is_none() {
                    return Err(
                        reader.invalid("NetCDF record dimension must be the first dimension")
                    );
                }
                indexes.push(index);
            }
            let attributes = reader.attributes()?;
            let kind = reader.kind()?;
            // The stored size overflows for large variables, so it is unused.
            reader.count()?;
            let begin = if reader.wide_offsets {
                reader.u64()?
            } else {
                reader.u32()?
            };
            Ok(Variable {
                name,
                dimensions: indexes,
                attributes,
                kind,
                begin,
            })
        })?;
        Ok((
            Header {
                records: (records != unknown).then_some(records),
                dimensions,
                attributes,
                variables,
            },
            self.offset,
        ))
    }

    fn invalid(&self, message: impl Into<String>) -> MolError {
        self.error(DiagnosticCode::InvalidData, message)
    }

    fn error(&self, code: DiagnosticCode, message: impl Into<String>) -> MolError {
        MolError::diagnostic(
            Diagnostic::error(code, message)
                .with_byte_offset(self.offset)
                .with_field("netcdf"),
        )
    }

    /// Grows the buffer while reading, so a corrupt length cannot request more
    /// memory than the file has data.
    fn bytes(&mut self, length: u64) -> MolResult<Vec<u8>> {
        let mut bytes = Vec::new();
        while (bytes.len() as u64) < length {
            let start = bytes.len();
            let wanted = (length - start as u64).min(READ_CHUNK_BYTES as u64) as usize;
            bytes.resize(start + wanted, 0);
            self.reader
                .read_exact(&mut bytes[start..])
                .map_err(|error| {
                    if error.kind() == std::io::ErrorKind::UnexpectedEof {
                        self.error(DiagnosticCode::TruncatedFrame, "NetCDF header is truncated")
                    } else {
                        io_error(error)
                    }
                })?;
            self.offset += wanted as u64;
        }
        Ok(bytes)
    }

    fn u32(&mut self) -> MolResult<u64> {
        let bytes = self.bytes(4)?;
        Ok(bytes
            .iter()
            .fold(0, |value, byte| value << 8 | u64::from(*byte)))
    }

    fn u64(&mut self) -> MolResult<u64> {
        Ok(self.u32()? << 32 | self.u32()?)
    }

    fn count(&mut self) -> MolResult<u64> {
        if self.wide_counts {
            self.u64()
        } else {
            self.u32()
        }
    }

    /// Reads `length` bytes and the padding to the next multiple of four.
    fn padded(&mut self, length: u64) -> MolResult<Vec<u8>> {
        let mut bytes = self.bytes(length)?;
        self.bytes(length.wrapping_neg() % 4)?;
        bytes.truncate(length as usize);
        Ok(bytes)
    }

    fn name(&mut self) -> MolResult<String> {
        let length = self.count()?;
        String::from_utf8(self.padded(length)?)
            .map_err(|_| self.invalid("NetCDF name is not valid UTF-8"))
    }

    fn kind(&mut self) -> MolResult<Type> {
        Ok(match self.u32()? {
            2 => Type::Text,
            1 | 7 => Type::Other(1),
            3 | 8 => Type::Other(2),
            4 | 9 => Type::Other(4),
            5 => Type::Float,
            6 => Type::Double,
            10 | 11 => Type::Other(8),
            other => return Err(self.invalid(format!("unknown NetCDF type {other}"))),
        })
    }

    fn list<T>(
        &mut self,
        tag: u64,
        name: &str,
        mut item: impl FnMut(&mut Self) -> MolResult<T>,
    ) -> MolResult<Vec<T>> {
        let found = self.u32()?;
        let count = self.count()?;
        if found != tag && (found != 0 || count != 0) {
            return Err(self.invalid(format!("invalid NetCDF {name} list")));
        }
        let mut items = Vec::new();
        for _ in 0..count {
            items.push(item(self)?);
        }
        Ok(items)
    }

    fn attributes(&mut self) -> MolResult<Attributes> {
        self.list(TAG_ATTRIBUTES, "attribute", |reader| {
            let name = reader.name()?;
            let kind = reader.kind()?;
            let count = reader.count()?;
            let length = count
                .checked_mul(kind.size())
                .ok_or_else(|| reader.invalid("NetCDF attribute is too large"))?;
            let bytes = reader.padded(length)?;
            let value = match (kind, &bytes[..]) {
                (Type::Text, bytes) => Attribute::Text(
                    String::from_utf8_lossy(bytes)
                        .trim_end_matches('\0')
                        .to_owned(),
                ),
                (Type::Float, &[a, b, c, d]) => {
                    Attribute::Number(f64::from(f32::from_be_bytes([a, b, c, d])))
                }
                (Type::Double, &[a, b, c, d, e, f, g, h]) => {
                    Attribute::Number(f64::from_be_bytes([a, b, c, d, e, f, g, h]))
                }
                _ => Attribute::Other,
            };
            Ok((name, value))
        })
    }
}

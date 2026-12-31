//! GROMACS XTC trajectory codec using XDR and the classic 1995 format.

use std::io::{Read, Write};

use mol_core::{Cell, Diagnostic, DiagnosticCode, Frame, MolError, MolResult, Periodicity, Time};

use crate::{Capabilities, Format, ReadStatus, TrajectoryReader, TrajectoryWriter, WriteSummary};

const XTC_MAGIC: i32 = 1995;
const FIRSTIDX: usize = 9;

const MAGICINTS: [i32; 73] = [
    0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 10, 12, 16, 20, 25, 32, 40, 50, 64, 80, 101, 128, 161, 203, 256,
    322, 406, 512, 645, 812, 1024, 1290, 1625, 2048, 2580, 3250, 4096, 5060, 6501, 8192, 10321,
    13003, 16384, 20642, 26007, 32768, 41285, 52015, 65536, 82570, 104031, 131072, 165140, 208063,
    262144, 330280, 416127, 524287, 660561, 832255, 1048576, 1321122, 1664510, 2097152, 2642245,
    3329021, 4194304, 5284491, 6658042, 8388607, 10568983, 13316085, 16777216,
];

#[derive(Default)]
struct BitWriter {
    bytes: Vec<u8>,
    current: u8,
    used: u8,
}

impl BitWriter {
    fn write_bits(&mut self, mut value: u32, mut count: u8) {
        while count > 0 {
            count -= 1;
            self.current = (self.current << 1) | ((value >> count) & 1) as u8;
            self.used += 1;
            if self.used == 8 {
                self.bytes.push(self.current);
                self.current = 0;
                self.used = 0;
            }
        }
        let _ = &mut value;
    }

    fn finish(mut self) -> Vec<u8> {
        if self.used > 0 {
            self.bytes.push(self.current << (8 - self.used));
        }
        self.bytes
    }
}

struct BitReader<'a> {
    bytes: &'a [u8],
    bit: usize,
}

impl<'a> BitReader<'a> {
    fn new(bytes: &'a [u8]) -> Self {
        Self { bytes, bit: 0 }
    }

    fn read_bits(&mut self, count: u8) -> MolResult<u32> {
        let count = count as usize;
        if count > 32 || self.bit.saturating_add(count) > self.bytes.len().saturating_mul(8) {
            return Err(MolError::invalid(
                "truncated XTC compressed coordinate bitstream",
            ));
        }
        let mut value = 0_u32;
        for _ in 0..count {
            let byte = self.bytes[self.bit / 8];
            let shift = 7 - (self.bit % 8);
            value = (value << 1) | u32::from((byte >> shift) & 1);
            self.bit += 1;
        }
        Ok(value)
    }
}

fn sizeofint(size: u32) -> u8 {
    32 - size.leading_zeros() as u8
}

fn sizeofints(sizes: [u32; 3]) -> u8 {
    let product = u128::from(sizes[0]) * u128::from(sizes[1]) * u128::from(sizes[2]);
    (128 - product.leading_zeros()) as u8
}

fn encode_ints(writer: &mut BitWriter, nums: [u32; 3], bits: u8, sizes: [u32; 3]) -> MolResult<()> {
    for (index, value) in nums.iter().enumerate() {
        if *value >= sizes[index] {
            return Err(MolError::invalid(
                "XTC integer is outside its encoded range",
            ));
        }
    }
    let packed = u128::from(nums[0]) * u128::from(sizes[1]) * u128::from(sizes[2])
        + u128::from(nums[1]) * u128::from(sizes[2])
        + u128::from(nums[2]);
    let mut bytes = [0_u8; 16];
    let mut remaining = packed;
    let mut count = 0;
    while remaining > 0 {
        bytes[count] = (remaining & 0xff) as u8;
        remaining >>= 8;
        count += 1;
    }
    if count == 0 {
        bytes[0] = 0;
        count = 1;
    }
    let bit_count = bits as usize;
    let full_bytes = bit_count / 8;
    let remaining_bits = bit_count % 8;
    if bit_count >= count * 8 {
        for byte in &bytes[..count] {
            writer.write_bits(u32::from(*byte), 8);
        }
        for _ in count..full_bytes {
            writer.write_bits(0, 8);
        }
        if remaining_bits > 0 {
            writer.write_bits(0, remaining_bits as u8);
        }
    } else {
        for byte in &bytes[..full_bytes] {
            writer.write_bits(u32::from(*byte), 8);
        }
        if remaining_bits > 0 {
            writer.write_bits(u32::from(bytes[full_bytes]), remaining_bits as u8);
        }
    }
    Ok(())
}

fn decode_ints(reader: &mut BitReader<'_>, bits: u8, sizes: [u32; 3]) -> MolResult<[u32; 3]> {
    let mut bytes = Vec::with_capacity((bits as usize).div_ceil(8));
    let mut remaining = bits;
    while remaining > 0 {
        let take = remaining.min(8);
        bytes.push(reader.read_bits(take)? as u8);
        remaining -= take;
    }
    let mut value = 0_u128;
    for (index, byte) in bytes.iter().enumerate() {
        value |= u128::from(*byte) << (index * 8);
    }
    let third = value % u128::from(sizes[2]);
    value /= u128::from(sizes[2]);
    let second = value % u128::from(sizes[1]);
    value /= u128::from(sizes[1]);
    if value > u128::from(u32::MAX) {
        return Err(MolError::invalid("decoded XTC integer overflow"));
    }
    Ok([value as u32, second as u32, third as u32])
}

fn write_i32(writer: &mut impl Write, value: i32) -> MolResult<()> {
    writer
        .write_all(&value.to_be_bytes())
        .map_err(|error| MolError::io(error.to_string()))
}

fn write_f32(writer: &mut impl Write, value: f32) -> MolResult<()> {
    writer
        .write_all(&value.to_be_bytes())
        .map_err(|error| MolError::io(error.to_string()))
}

fn write_opaque(writer: &mut impl Write, bytes: &[u8]) -> MolResult<()> {
    writer
        .write_all(bytes)
        .map_err(|error| MolError::io(error.to_string()))?;
    let padding = (4 - bytes.len() % 4) % 4;
    if padding > 0 {
        writer
            .write_all(&[0_u8; 3][..padding])
            .map_err(|error| MolError::io(error.to_string()))?;
    }
    Ok(())
}

fn coordinate_sizes(minint: [i32; 3], maxint: [i32; 3]) -> MolResult<[u32; 3]> {
    let mut sizes = [0_u32; 3];
    for axis in 0..3 {
        let size = i64::from(maxint[axis]) - i64::from(minint[axis]) + 1;
        if size <= 0 || size > i64::from(u32::MAX) {
            return Err(MolError::invalid("invalid XTC coordinate integer range"));
        }
        sizes[axis] = size as u32;
    }
    Ok(sizes)
}

fn encode_coordinates(
    positions: &[f64],
    precision: f32,
) -> MolResult<(Vec<u8>, [i32; 3], [i32; 3])> {
    let natoms = positions.len() / 3;
    let mut integers = Vec::with_capacity(natoms);
    let mut minint = [i32::MAX; 3];
    let mut maxint = [i32::MIN; 3];
    for xyz in positions.as_chunks::<3>().0 {
        let mut quantized = [0_i32; 3];
        for axis in 0..3 {
            let scaled = (xyz[axis] as f32) * precision;
            if !scaled.is_finite() || scaled.abs() > (i32::MAX - 2) as f32 {
                return Err(MolError::invalid("XTC coordinate scaling overflows i32"));
            }
            let rounded = if scaled >= 0.0 {
                scaled + 0.5
            } else {
                scaled - 0.5
            };
            quantized[axis] = rounded as i32;
            minint[axis] = minint[axis].min(quantized[axis]);
            maxint[axis] = maxint[axis].max(quantized[axis]);
        }
        integers.push(quantized);
    }
    let sizes = coordinate_sizes(minint, maxint)?;
    let large = sizes.iter().any(|size| *size > 0x00ff_ffff);
    let bitsizeint = sizes.map(sizeofint);
    let bitsize = if large { 0 } else { sizeofints(sizes) };
    let mut bits = BitWriter::default();
    for xyz in &integers {
        let relative = [
            (xyz[0] as i64 - minint[0] as i64) as u32,
            (xyz[1] as i64 - minint[1] as i64) as u32,
            (xyz[2] as i64 - minint[2] as i64) as u32,
        ];
        if large {
            for axis in 0..3 {
                bits.write_bits(relative[axis], bitsizeint[axis]);
            }
        } else {
            encode_ints(&mut bits, relative, bitsize, sizes)?;
        }
        bits.write_bits(0, 1);
    }
    Ok((bits.finish(), minint, maxint))
}

fn decode_coordinates(
    bytes: &[u8],
    natoms: usize,
    precision: f32,
    minint: [i32; 3],
    maxint: [i32; 3],
    smallidx: usize,
) -> MolResult<Vec<f64>> {
    if !precision.is_finite() || precision <= 0.0 {
        return Err(MolError::invalid(
            "XTC precision must be positive and finite",
        ));
    }
    if smallidx < FIRSTIDX || smallidx >= MAGICINTS.len() {
        return Err(MolError::invalid(
            "XTC smallidx is outside the supported range",
        ));
    }
    let sizes = coordinate_sizes(minint, maxint)?;
    let large = sizes.iter().any(|size| *size > 0x00ff_ffff);
    let bitsizeint = sizes.map(sizeofint);
    let bitsize = if large { 0 } else { sizeofints(sizes) };
    let mut reader = BitReader::new(bytes);
    let mut positions = Vec::with_capacity(natoms * 3);
    let mut prevcoord;
    let mut smallidx = smallidx;
    let mut smaller = MAGICINTS[(smallidx - 1).max(FIRSTIDX)] / 2;
    let mut smallnum = MAGICINTS[smallidx] / 2;
    let mut sizesmall = [MAGICINTS[smallidx] as u32; 3];
    let mut run = 0_i32;
    let mut atom = 0_usize;
    let inverse_precision = 1.0_f32 / precision;
    while atom < natoms {
        let mut thiscoord = if large {
            [
                reader.read_bits(bitsizeint[0])? as i32,
                reader.read_bits(bitsizeint[1])? as i32,
                reader.read_bits(bitsizeint[2])? as i32,
            ]
        } else {
            let decoded = decode_ints(&mut reader, bitsize, sizes)?;
            decoded.map(|value| value as i32)
        };
        for axis in 0..3 {
            thiscoord[axis] = thiscoord[axis]
                .checked_add(minint[axis])
                .ok_or_else(|| MolError::invalid("XTC coordinate integer overflow"))?;
        }
        atom += 1;
        prevcoord = thiscoord;
        let mut is_smaller = 0_i32;
        if reader.read_bits(1)? == 1 {
            run = reader.read_bits(5)? as i32;
            is_smaller = run % 3;
            run -= is_smaller;
            is_smaller -= 1;
        }
        if atom + (run as usize) / 3 > natoms {
            return Err(MolError::invalid(
                "XTC run length exceeds the frame particle count",
            ));
        }
        if run > 0 {
            for step in (0..run).step_by(3) {
                let mut decoded =
                    decode_ints(&mut reader, smallidx as u8, sizesmall)?.map(|value| value as i32);
                atom += 1;
                for axis in 0..3 {
                    decoded[axis] = decoded[axis]
                        .checked_add(prevcoord[axis])
                        .and_then(|value| value.checked_sub(smallnum))
                        .ok_or_else(|| MolError::invalid("XTC coordinate integer overflow"))?;
                }
                if step == 0 {
                    std::mem::swap(&mut prevcoord, &mut decoded);
                    for value in prevcoord {
                        positions.push((value as f32 * inverse_precision) as f64);
                    }
                } else {
                    prevcoord = decoded;
                }
                for value in decoded {
                    positions.push((value as f32 * inverse_precision) as f64);
                }
            }
        } else {
            for value in thiscoord {
                positions.push((value as f32 * inverse_precision) as f64);
            }
        }
        let next_smallidx = smallidx as i32 + is_smaller;
        if next_smallidx < FIRSTIDX as i32 || next_smallidx as usize >= MAGICINTS.len() {
            return Err(MolError::invalid(
                "XTC smallidx changed outside the supported range",
            ));
        }
        smallidx = next_smallidx as usize;
        if is_smaller < 0 {
            smallnum = smaller;
            smaller = if smallidx > FIRSTIDX {
                MAGICINTS[smallidx - 1] / 2
            } else {
                0
            };
        } else if is_smaller > 0 {
            smaller = smallnum;
            smallnum = MAGICINTS[smallidx] / 2;
        }
        sizesmall = [MAGICINTS[smallidx] as u32; 3];
    }
    if atom != natoms || positions.len() != natoms * 3 {
        return Err(MolError::invalid(
            "XTC compressed coordinate count mismatch",
        ));
    }
    Ok(positions)
}

pub struct XtcReader<R> {
    reader: R,
    frame_index: u64,
    expected_particles: Option<usize>,
    byte_offset: u64,
    terminated: bool,
    diagnostic: Option<Diagnostic>,
}

impl<R: Read> XtcReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            frame_index: 0,
            expected_particles: None,
            byte_offset: 0,
            terminated: false,
            diagnostic: None,
        }
    }

    pub fn frame_index(&self) -> u64 {
        self.frame_index
    }

    fn read_bytes(&mut self, bytes: &mut [u8], allow_eof: bool) -> MolResult<bool> {
        let mut filled = 0;
        while filled < bytes.len() {
            match self.reader.read(&mut bytes[filled..]) {
                Ok(0) => {
                    if filled == 0 && allow_eof {
                        return Ok(false);
                    }
                    return Err(self.truncated("truncated XTC frame"));
                }
                Ok(count) => filled += count,
                Err(error) => return Err(MolError::io(error.to_string())),
            }
        }
        self.byte_offset += bytes.len() as u64;
        Ok(true)
    }

    fn read_i32(&mut self) -> MolResult<i32> {
        let mut bytes = [0_u8; 4];
        self.read_bytes(&mut bytes, false)?;
        Ok(i32::from_be_bytes(bytes))
    }

    fn read_f32(&mut self) -> MolResult<f32> {
        let mut bytes = [0_u8; 4];
        self.read_bytes(&mut bytes, false)?;
        Ok(f32::from_be_bytes(bytes))
    }

    fn invalid(&self, message: impl Into<String>) -> MolError {
        MolError::diagnostic(
            Diagnostic::error(DiagnosticCode::InvalidData, message)
                .with_frame(self.frame_index)
                .with_byte_offset(self.byte_offset)
                .with_field("xtc"),
        )
    }

    fn truncated(&self, message: impl Into<String>) -> MolError {
        MolError::diagnostic(
            Diagnostic::error(DiagnosticCode::TruncatedFrame, message)
                .with_frame(self.frame_index)
                .with_byte_offset(self.byte_offset)
                .with_field("xtc"),
        )
    }
}

impl<R: Read> TrajectoryReader for XtcReader<R> {
    fn capabilities(&self) -> Capabilities {
        Format::Xtc.capabilities()
    }

    fn read_into(&mut self, frame: &mut Frame) -> MolResult<ReadStatus> {
        if self.terminated {
            return Ok(ReadStatus::End);
        }
        let result = self.read_frame(Some(frame));
        match result {
            Ok(status) => Ok(status),
            Err(MolError::Diagnostic { diagnostic })
                if diagnostic.code == DiagnosticCode::TruncatedFrame =>
            {
                self.terminated = true;
                self.diagnostic = Some(*diagnostic);
                *frame = Frame::empty();
                Ok(ReadStatus::Truncated)
            }
            Err(error) => {
                self.terminated = true;
                *frame = Frame::empty();
                Err(error)
            }
        }
    }

    fn skip_frames(&mut self, count: u64) -> MolResult<u64> {
        for skipped in 0..count {
            if self.terminated {
                return Ok(skipped);
            }
            match self.read_frame(None) {
                Ok(ReadStatus::Ready) => {}
                Ok(_) => return Ok(skipped),
                Err(error) => {
                    self.terminated = true;
                    if let MolError::Diagnostic { diagnostic } = &error {
                        self.diagnostic = Some((**diagnostic).clone());
                    }
                    return Err(error);
                }
            }
        }
        Ok(count)
    }

    fn last_diagnostic(&self) -> Option<&Diagnostic> {
        self.diagnostic.as_ref()
    }
}

impl<R: Read> XtcReader<R> {
    /// Without a frame, the coordinates are read but not decompressed.
    fn read_frame(&mut self, frame: Option<&mut Frame>) -> MolResult<ReadStatus> {
        let mut magic_bytes = [0_u8; 4];
        if !self.read_bytes(&mut magic_bytes, true)? {
            return Ok(ReadStatus::End);
        }
        let magic = i32::from_be_bytes(magic_bytes);
        if magic != XTC_MAGIC {
            return Err(self.invalid(format!("invalid XTC magic {magic}")));
        }
        let natoms = self.read_i32()?;
        if natoms <= 0 {
            return Err(self.invalid("XTC particle count must be positive"));
        }
        let natoms = natoms as usize;
        if let Some(expected) = self.expected_particles {
            if natoms != expected {
                return Err(self.invalid(format!(
                    "XTC particle count changed from {expected} to {natoms}"
                )));
            }
        }
        let step = self.read_i32()?;
        let time = self.read_f32()?;
        if !time.is_finite() {
            return Err(self.invalid("XTC time is not finite"));
        }
        let time =
            Time::from_ps(f64::from(time)).map_err(|error| self.invalid(error.to_string()))?;
        let mut box_values = [0.0_f32; 9];
        for value in &mut box_values {
            *value = self.read_f32()?;
            if !value.is_finite() {
                return Err(self.invalid("XTC box component is not finite"));
            }
        }
        let cell = if box_values.iter().all(|value| *value == 0.0) {
            None
        } else {
            let values = box_values.map(f64::from);
            Some(
                Cell::new(
                    [
                        [values[0], values[1], values[2]],
                        [values[3], values[4], values[5]],
                        [values[6], values[7], values[8]],
                    ],
                    [Periodicity::Periodic; 3],
                )
                .map_err(|error| self.invalid(error.to_string()))?,
            )
        };
        let coordinate_count = self.read_i32()?;
        if coordinate_count != natoms as i32 {
            return Err(self.invalid(format!(
                "XTC coordinate count {coordinate_count} does not match header particle count {natoms}"
            )));
        }
        let positions = if natoms <= 9 {
            let mut positions = Vec::new();
            positions.try_reserve_exact(natoms * 3).map_err(|error| {
                self.invalid(format!("cannot allocate XTC coordinates: {error}"))
            })?;
            for _ in 0..natoms * 3 {
                let value = self.read_f32()?;
                if !value.is_finite() {
                    return Err(self.invalid("XTC coordinate is not finite"));
                }
                positions.push(f64::from(value));
            }
            positions
        } else {
            let precision = self.read_f32()?;
            let minint = [self.read_i32()?, self.read_i32()?, self.read_i32()?];
            let maxint = [self.read_i32()?, self.read_i32()?, self.read_i32()?];
            let smallidx = self.read_i32()?;
            if smallidx < 0 {
                return Err(self.invalid("XTC smallidx is negative"));
            }
            let byte_count = self.read_i32()?;
            if byte_count <= 0 {
                return Err(self.invalid("XTC compressed byte count must be positive"));
            }
            let byte_count = byte_count as usize;
            let maximum = natoms.saturating_mul(16).saturating_add(1024);
            if byte_count > maximum {
                return Err(self.invalid(format!(
                    "XTC compressed byte count {byte_count} exceeds the {maximum}-byte safety bound"
                )));
            }
            let padding = (4 - byte_count % 4) % 4;
            let padded = byte_count
                .checked_add(padding)
                .filter(|value| value % 4 == 0)
                .ok_or_else(|| self.invalid("XTC opaque length overflow"))?;
            let mut opaque = vec![0_u8; padded];
            self.read_bytes(&mut opaque, false)?;
            if frame.is_some() {
                decode_coordinates(
                    &opaque[..byte_count],
                    natoms,
                    precision,
                    minint,
                    maxint,
                    smallidx as usize,
                )?
            } else {
                Vec::new()
            }
        };
        if let Some(frame) = frame {
            frame.clear_optional_fields();
            frame
                .set_positions(positions)
                .map_err(|error| self.invalid(error.to_string()))?;
            frame.set_step(Some(i64::from(step)));
            frame.set_time(Some(time))?;
            frame.set_cell(cell)?;
        }
        self.expected_particles.get_or_insert(natoms);
        self.frame_index += 1;
        self.diagnostic = None;
        Ok(ReadStatus::Ready)
    }
}

pub struct XtcWriter<W> {
    writer: W,
    precision: f32,
    frames: u64,
    particles: usize,
    failed: bool,
}

impl<W: Write> XtcWriter<W> {
    pub fn new(writer: W, precision: f32) -> Self {
        Self {
            writer,
            precision,
            frames: 0,
            particles: 0,
            failed: false,
        }
    }
}

impl<W: Write> TrajectoryWriter for XtcWriter<W> {
    fn capabilities(&self) -> Capabilities {
        Format::Xtc.capabilities()
    }

    fn write_frame(&mut self, frame: &Frame) -> MolResult<()> {
        if self.failed {
            return Err(MolError::io("XTC writer is in a failed state"));
        }
        frame.validate()?;
        if !self.precision.is_finite() || self.precision <= 0.0 {
            return Err(MolError::invalid(
                "XTC precision must be positive and finite",
            ));
        }
        if frame.velocities().is_some() || frame.forces().is_some() {
            return Err(MolError::unsupported(
                "XTC cannot preserve velocities or forces",
            ));
        }
        let step = frame
            .step()
            .ok_or_else(|| MolError::unsupported("XTC writing requires an explicit step"))?;
        let step = i32::try_from(step)
            .map_err(|_| MolError::invalid("XTC step does not fit in a signed 32-bit integer"))?;
        let time = frame
            .time()
            .ok_or_else(|| MolError::unsupported("XTC writing requires an explicit time"))?;
        let time = time.as_ps() as f32;
        if !time.is_finite() {
            return Err(MolError::invalid(
                "XTC time does not fit in a finite 32-bit float",
            ));
        }
        if self.frames > 0 && frame.particle_count() != self.particles {
            return Err(MolError::invalid(
                "XTC particle count changed between frames",
            ));
        }
        let natoms = i32::try_from(frame.particle_count())
            .map_err(|_| MolError::invalid("XTC particle count does not fit in i32"))?;
        if natoms <= 0 {
            return Err(MolError::invalid("XTC particle count must be positive"));
        }
        let result = (|| -> MolResult<()> {
            write_i32(&mut self.writer, XTC_MAGIC)?;
            write_i32(&mut self.writer, natoms)?;
            write_i32(&mut self.writer, step)?;
            write_f32(&mut self.writer, time)?;
            if let Some(cell) = frame.cell() {
                for row in cell.vectors {
                    for value in row {
                        let value = value as f32;
                        if !value.is_finite() {
                            return Err(MolError::invalid("XTC box component is not finite"));
                        }
                        write_f32(&mut self.writer, value)?;
                    }
                }
            } else {
                for _ in 0..9 {
                    write_f32(&mut self.writer, 0.0)?;
                }
            }
            write_i32(&mut self.writer, natoms)?;
            if frame.particle_count() <= 9 {
                for value in frame.positions() {
                    let value = *value as f32;
                    if !value.is_finite() {
                        return Err(MolError::invalid("XTC coordinate is not finite"));
                    }
                    write_f32(&mut self.writer, value)?;
                }
            } else {
                write_f32(&mut self.writer, self.precision)?;
                let (bytes, minint, maxint) =
                    encode_coordinates(frame.positions(), self.precision)?;
                for value in minint {
                    write_i32(&mut self.writer, value)?;
                }
                for value in maxint {
                    write_i32(&mut self.writer, value)?;
                }
                write_i32(&mut self.writer, FIRSTIDX as i32)?;
                let byte_count = i32::try_from(bytes.len())
                    .map_err(|_| MolError::invalid("XTC compressed frame is too large"))?;
                write_i32(&mut self.writer, byte_count)?;
                write_opaque(&mut self.writer, &bytes)?;
            }
            Ok(())
        })();
        if let Err(error) = result {
            self.failed = true;
            return Err(error);
        }
        self.frames += 1;
        self.particles = frame.particle_count();
        Ok(())
    }

    fn finish(mut self) -> MolResult<WriteSummary> {
        if self.failed {
            return Err(MolError::io("XTC writer is in a failed state"));
        }
        self.writer
            .flush()
            .map_err(|error| MolError::io(error.to_string()))?;
        Ok(WriteSummary {
            format: Format::Xtc,
            frames: self.frames,
            particles: self.particles,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn make_frame(natoms: usize, offset: f64) -> Frame {
        let mut positions = Vec::with_capacity(natoms * 3);
        for atom in 0..natoms {
            positions.extend_from_slice(&[
                offset + atom as f64 * 0.137,
                -0.4 + atom as f64 * 0.071,
                0.9 - atom as f64 * 0.053,
            ]);
        }
        let mut frame = Frame::new(positions).unwrap();
        frame.set_step(Some(4500));
        frame.set_time(Some(Time::from_ps(9.0).unwrap())).unwrap();
        frame
            .set_cell(Some(
                Cell::new(
                    [[4.0, 0.1, 0.2], [0.3, 4.5, 0.4], [0.5, 0.6, 5.0]],
                    [Periodicity::Periodic; 3],
                )
                .unwrap(),
            ))
            .unwrap();
        frame
    }

    fn round_trip(natoms: usize) -> (Frame, Frame) {
        let input = make_frame(natoms, -0.37);
        let mut output = Vec::new();
        let mut writer = XtcWriter::new(&mut output, 1000.0);
        writer.write_frame(&input).unwrap();
        writer.finish().unwrap();
        let mut reader = XtcReader::new(Cursor::new(output));
        let mut decoded = Frame::empty();
        assert_eq!(reader.read_into(&mut decoded).unwrap(), ReadStatus::Ready);
        assert_eq!(reader.read_into(&mut decoded).unwrap(), ReadStatus::End);
        (input, decoded)
    }

    #[test]
    fn round_trips_uncompressed_small_frames() {
        for natoms in [1, 9] {
            let (input, decoded) = round_trip(natoms);
            assert_eq!(decoded.particle_count(), natoms);
            assert_eq!(decoded.step(), Some(4500));
            assert_eq!(decoded.time(), input.time());
            for (actual, expected) in decoded.positions().iter().zip(input.positions()) {
                assert!((actual - expected).abs() < 1.0e-6);
            }
            for (actual, expected) in decoded
                .cell()
                .unwrap()
                .vectors
                .iter()
                .flatten()
                .zip(input.cell().unwrap().vectors.iter().flatten())
            {
                assert!((actual - expected).abs() < 1.0e-6);
            }
        }
    }

    #[test]
    fn round_trips_compressed_frames_with_quantization_budget() {
        for natoms in [10, 12, 100] {
            let (input, decoded) = round_trip(natoms);
            assert_eq!(decoded.particle_count(), natoms);
            assert_eq!(decoded.step(), Some(4500));
            assert_eq!(decoded.time(), input.time());
            for (index, (actual, expected)) in decoded
                .positions()
                .iter()
                .zip(input.positions())
                .enumerate()
            {
                assert!(
                    (actual - expected).abs() <= 0.0005 + 1.0e-6,
                    "natoms={natoms} index={index} actual={actual} expected={expected}"
                );
            }
        }
    }

    #[test]
    fn reads_external_reference_fixture_and_frame_90() {
        let bytes = include_bytes!("../../../tests/fixtures/run.xtc");
        let mut reader = XtcReader::new(Cursor::new(bytes));
        let mut frame = Frame::empty();
        let mut hash = 0xcbf29ce484222325_u64;
        for index in 0..100 {
            assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
            assert_eq!(frame.particle_count(), 12);
            assert_eq!(frame.step(), Some(index * 50));
            assert!((frame.time().unwrap().as_ps() - index as f64 * 0.1).abs() < 1.0e-6);
            hash = hash_u32(hash, 12);
            hash = hash_u32(hash, frame.step().unwrap() as u32);
            hash = hash_float(hash, frame.time().unwrap().as_ps() as f32);
            for value in frame.cell().unwrap().vectors.iter().flatten() {
                hash = hash_float(hash, *value as f32);
            }
            for value in frame.positions() {
                hash = hash_float(hash, *value as f32);
            }
            if index == 0 {
                assert!((frame.positions()[0] - 0.1).abs() < 0.0005);
                assert!((frame.positions()[1] - 0.2).abs() < 0.0005);
                assert!((frame.positions()[2] - 0.3).abs() < 0.0005);
            }
            if index == 90 {
                assert!((frame.positions()[0] - 0.19).abs() < 0.0005);
                assert!((frame.positions()[1] - 0.245).abs() < 0.0005);
                assert!(
                    (frame.positions()[2] - 0.2775).abs() <= 0.0005 + 1.0e-6,
                    "frame 90 z actual={} expected=0.2775",
                    frame.positions()[2]
                );
            }
        }
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
        assert_eq!(hash, 0xff1750f580aabdd3);
    }

    fn hash_u32(mut hash: u64, value: u32) -> u64 {
        for shift in [24, 16, 8, 0] {
            hash ^= u64::from((value >> shift) & 0xff);
            hash = hash.wrapping_mul(0x100000001b3);
        }
        hash
    }

    fn hash_float(hash: u64, value: f32) -> u64 {
        hash_u32(hash, value.to_bits())
    }

    #[test]
    fn reports_truncated_external_frame_and_invalid_magic() {
        let bytes = include_bytes!("../../../tests/fixtures/run.xtc");
        let mut reader = XtcReader::new(Cursor::new(&bytes[..bytes.len() - 1]));
        let mut frame = Frame::empty();
        for _ in 0..99 {
            assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        }
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Truncated);
        assert_eq!(frame.particle_count(), 0);
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);

        let mut reader = XtcReader::new(Cursor::new(b"not an xtc file"));
        assert!(reader.read_into(&mut frame).is_err());
    }

    #[test]
    fn rejects_missing_step_time_and_velocities() {
        let mut output = Vec::new();
        let mut writer = XtcWriter::new(&mut output, 1000.0);
        let mut frame = make_frame(10, 0.0);
        frame.set_step(None);
        assert!(writer.write_frame(&frame).is_err());

        let mut writer = XtcWriter::new(&mut output, 1000.0);
        let mut frame = make_frame(10, 0.0);
        frame.set_time(None).unwrap();
        assert!(writer.write_frame(&frame).is_err());

        let mut writer = XtcWriter::new(&mut output, 1000.0);
        let mut frame = make_frame(10, 0.0);
        frame.set_velocities(Some(vec![0.0; 30])).unwrap();
        assert!(writer.write_frame(&frame).is_err());
    }
}

//! What the readers of force-field XML files share.

use std::fs;
use std::path::Path;
use std::str::FromStr;
use std::sync::Arc;

use mol_core::{Diagnostic, DiagnosticCode, MolError, MolResult};
use mol_forcefield::RuleSource;
use roxmltree::{Document, Node};

pub(crate) fn read_text(path: &Path, limit: usize) -> MolResult<String> {
    let fail = |error: std::io::Error| {
        MolError::io(format!(
            "cannot read force field {}: {error}",
            path.display()
        ))
    };
    if fs::metadata(path).map_err(fail)?.len() > limit as u64 {
        return Err(MolError::invalid(format!(
            "force field {} exceeds the size limit",
            path.display()
        )));
    }
    fs::read_to_string(path).map_err(fail)
}

/// Nesting that no engine file comes near. The XML parser calls itself for every
/// level and would overflow the stack of a small thread at a few thousand.
const MAX_DEPTH: usize = 256;

pub(crate) fn parse_xml(text: &str) -> Result<Document<'_>, String> {
    if nesting(text) > MAX_DEPTH {
        return Err(format!("elements are nested deeper than {MAX_DEPTH}"));
    }
    Document::parse(text).map_err(|error| error.to_string())
}

/// Greatest depth of open elements, for well-formed text.
fn nesting(text: &str) -> usize {
    let mut depth = 0_usize;
    let mut deepest = 0;
    let mut rest = text;
    while let Some(start) = rest.find('<') {
        rest = &rest[start..];
        let skipped = [("<!--", "-->"), ("<![CDATA[", "]]>"), ("<?", "?>")]
            .into_iter()
            .find(|(open, _)| rest.starts_with(open));
        if let Some((open, close)) = skipped {
            rest = rest[open.len()..]
                .find(close)
                .map_or("", |end| &rest[open.len() + end + close.len()..]);
            continue;
        }
        // The end of the tag is the first bracket outside of quotes.
        let mut quote = None;
        let end = rest.bytes().position(|byte| match (quote, byte) {
            (Some(open), _) => {
                if byte == open {
                    quote = None;
                }
                false
            }
            (None, b'"' | b'\'') => {
                quote = Some(byte);
                false
            }
            (None, _) => byte == b'>',
        });
        let tag = &rest[..end.unwrap_or(rest.len())];
        if tag.starts_with("</") {
            depth = depth.saturating_sub(1);
        } else if !tag.ends_with('/') {
            depth += 1;
            deepest = deepest.max(depth);
        }
        rest = &rest[tag.len()..];
    }
    deepest
}

pub(crate) fn parse<'a>(path: &Path, text: &'a str, root: &str) -> MolResult<Document<'a>> {
    let document = parse_xml(text).map_err(|error| {
        MolError::diagnostic(
            Diagnostic::error(DiagnosticCode::InvalidData, format!("invalid XML: {error}"))
                .with_path(path.display().to_string()),
        )
    })?;
    let found = document.root_element().tag_name().name();
    if found != root {
        return Err(MolError::invalid(format!(
            "{} is not a force field of the expected kind: its root element is <{found}>, not <{root}>",
            path.display()
        )));
    }
    Ok(document)
}

pub(crate) fn elements<'a, 'input: 'a>(
    parent: Node<'a, 'input>,
    name: &'static str,
) -> impl Iterator<Item = Node<'a, 'input>> {
    parent
        .children()
        .filter(move |node| node.is_element() && node.tag_name().name() == name)
}

pub(crate) struct File<'a> {
    pub name: Arc<str>,
    pub document: Document<'a>,
    /// Byte offsets at which lines start.
    lines: Vec<usize>,
}

impl<'a> File<'a> {
    pub fn new(path: &Path, text: &str, document: Document<'a>) -> Self {
        Self {
            name: path.display().to_string().into(),
            document,
            lines: std::iter::once(0)
                .chain(text.match_indices('\n').map(|(offset, _)| offset + 1))
                .collect(),
        }
    }

    pub fn source(&self, node: Node<'_, '_>) -> RuleSource {
        let line = self
            .lines
            .partition_point(|start| *start <= node.range().start);
        RuleSource {
            file: Arc::clone(&self.name),
            line: u32::try_from(line).unwrap_or(u32::MAX),
        }
    }

    pub fn invalid(&self, node: Node<'_, '_>, message: impl std::fmt::Display) -> MolError {
        MolError::invalid(format!("{}: {message}", self.source(node)))
    }

    pub fn unsupported(&self, node: Node<'_, '_>, message: impl std::fmt::Display) -> MolError {
        MolError::unsupported(format!("{}: {message}", self.source(node)))
    }

    pub fn sections<'b>(&'b self, name: &'static str) -> impl Iterator<Item = Node<'b, 'a>> {
        elements(self.document.root_element(), name)
    }

    pub fn text<'b>(&self, node: Node<'b, '_>, name: &str) -> MolResult<&'b str> {
        node.attribute(name).ok_or_else(|| {
            self.invalid(
                node,
                format!("<{}> has no {name} attribute", node.tag_name().name()),
            )
        })
    }

    pub fn parse_value<T: FromStr>(
        &self,
        node: Node<'_, '_>,
        name: &str,
        text: &str,
    ) -> MolResult<T> {
        text.trim()
            .parse()
            .map_err(|_| self.invalid(node, format!("{name}=\"{text}\" is not a valid number")))
    }

    pub fn number(&self, node: Node<'_, '_>, name: &str) -> MolResult<f64> {
        let value = self.parse_value::<f64>(node, name, self.text(node, name)?)?;
        if value.is_finite() {
            Ok(value)
        } else {
            Err(self.invalid(node, format!("{name} is not finite")))
        }
    }

    pub fn optional_number(&self, node: Node<'_, '_>, name: &str) -> MolResult<Option<f64>> {
        node.attribute(name)
            .map(|_| self.number(node, name))
            .transpose()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nesting_counts_only_open_elements() {
        let text = "<?xml version=\"1.0\"?><!-- <a><a><a> --><s><p x=\"/>\" y='<q>'/><q><![CDATA[<z><z>]]><r a=\">\"></r></q><t/></s>";
        assert_eq!(nesting(text), 3);
        assert!(Document::parse("<s><p x=\"/>\"/></s>").is_ok());
        let deep = |levels: usize| format!("{}{}", "<a>".repeat(levels), "</a>".repeat(levels));
        assert!(parse_xml(&deep(MAX_DEPTH)).is_ok());
        assert!(parse_xml(&deep(1_000_000)).unwrap_err().contains("nested"));
        // Unfinished text ends the count and is left to the parser.
        assert!(parse_xml("<a><!-- ").is_err() && parse_xml("<a b=\"").is_err());
    }
}

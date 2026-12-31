use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

use mol_core::{Diagnostic, DiagnosticCode, MolError, MolResult};

#[derive(Debug, Clone)]
pub struct GromacsReadOptions {
    /// Directories that files may be read from. When empty, the directory of the
    /// topology being read and the current directory are used.
    pub include_roots: Vec<PathBuf>,
    /// Macros defined before the topology is read, with their values. The MDP
    /// entry `define` holds them; see [`super::GromacsMdp::defines`].
    pub defines: Vec<(String, String)>,
    pub max_include_depth: usize,
    pub max_files: usize,
    pub max_expanded_bytes: usize,
    pub max_nonbonded_pairs: usize,
    pub max_atoms: usize,
}

impl GromacsReadOptions {
    pub fn new(topology_directory: impl Into<PathBuf>) -> Self {
        Self {
            include_roots: vec![topology_directory.into()],
            defines: Vec::new(),
            max_include_depth: 32,
            max_files: 256,
            max_expanded_bytes: 16 * 1024 * 1024,
            max_nonbonded_pairs: 1_000_000,
            max_atoms: 1_000_000,
        }
    }
}

impl Default for GromacsReadOptions {
    fn default() -> Self {
        let mut options = Self::new(Path::new("."));
        options.include_roots.clear();
        options
    }
}

#[derive(Debug, Clone)]
pub(crate) struct SourceLine {
    pub text: String,
    pub path: PathBuf,
    pub line: usize,
    /// Value of `_FF_AMBER_LEAP_ATOM_REORDERING` for this data line.
    pub leap_reordering: bool,
}

impl SourceLine {
    pub fn location(&self) -> String {
        format!("{}:{}", self.path.display(), self.line)
    }
}

#[derive(Debug)]
struct Conditional {
    parent_active: bool,
    condition: bool,
    active: bool,
    else_seen: bool,
}

pub(crate) struct Preprocessor {
    options: GromacsReadOptions,
    roots: Vec<PathBuf>,
    macros: HashMap<String, String>,
    files_read: usize,
    input_bytes: usize,
    expanded_bytes: usize,
}

impl Preprocessor {
    pub fn new(options: GromacsReadOptions) -> MolResult<Self> {
        let mut roots = Vec::new();
        for root in &options.include_roots {
            let canonical = fs::canonicalize(root).map_err(|error| {
                MolError::invalid(format!(
                    "cannot canonicalize GROMACS include root {}: {error}",
                    root.display()
                ))
            })?;
            if !canonical.is_dir() {
                return Err(MolError::invalid(format!(
                    "GROMACS include root is not a directory: {}",
                    root.display()
                )));
            }
            if !roots.contains(&canonical) {
                roots.push(canonical);
            }
        }
        let mut macros = HashMap::new();
        for (name, value) in &options.defines {
            if !is_identifier(name) {
                return Err(MolError::invalid(format!(
                    "invalid GROMACS macro name {name}"
                )));
            }
            macros.insert(name.clone(), value.clone());
        }
        Ok(Self {
            options,
            roots,
            macros,
            files_read: 0,
            input_bytes: 0,
            expanded_bytes: 0,
        })
    }

    pub fn process(&mut self, path: &Path) -> MolResult<Vec<SourceLine>> {
        let canonical = fs::canonicalize(path).map_err(|error| {
            MolError::invalid(format!(
                "cannot open GROMACS topology {}: {error}",
                path.display()
            ))
        })?;
        if self.roots.is_empty() {
            self.roots.extend(canonical.parent().map(Path::to_path_buf));
            self.roots.extend(fs::canonicalize("."));
        }
        self.require_under_root(&canonical)?;
        let mut stack = Vec::new();
        let lines = self.process_file(&canonical, 0, &mut stack)?;
        if !stack.is_empty() {
            return Err(MolError::invalid(
                "unterminated GROMACS preprocessor conditional",
            ));
        }
        Ok(lines)
    }

    fn process_file(
        &mut self,
        path: &Path,
        depth: usize,
        include_stack: &mut Vec<PathBuf>,
    ) -> MolResult<Vec<SourceLine>> {
        if depth > self.options.max_include_depth {
            return Err(MolError::invalid(format!(
                "GROMACS include depth exceeds {}",
                self.options.max_include_depth
            )));
        }
        if include_stack.contains(&path.to_path_buf()) {
            return Err(MolError::invalid(format!(
                "GROMACS include cycle at {}",
                path.display()
            )));
        }
        self.files_read += 1;
        if self.files_read > self.options.max_files {
            return Err(MolError::invalid(format!(
                "GROMACS include count exceeds {}",
                self.options.max_files
            )));
        }
        let metadata = fs::metadata(path).map_err(|error| {
            MolError::invalid(format!(
                "cannot stat GROMACS file {}: {error}",
                path.display()
            ))
        })?;
        if metadata.len() > self.options.max_expanded_bytes as u64 {
            return Err(MolError::invalid(format!(
                "GROMACS file {} exceeds the size limit",
                path.display()
            )));
        }
        let text = fs::read_to_string(path).map_err(|error| {
            MolError::invalid(format!(
                "cannot read GROMACS file {}: {error}",
                path.display()
            ))
        })?;
        self.input_bytes = self
            .input_bytes
            .checked_add(text.len())
            .filter(|value| *value <= self.options.max_expanded_bytes)
            .ok_or_else(|| MolError::invalid("GROMACS input exceeds the size limit".to_owned()))?;

        include_stack.push(path.to_path_buf());
        let mut output = Vec::new();
        let mut conditionals = Vec::new();
        let logical_lines = logical_lines(&text)?;
        for (line_number, logical) in logical_lines {
            let without_comment = strip_comment(&logical);
            let trimmed = without_comment.trim();
            if trimmed.is_empty() {
                continue;
            }
            let active = conditionals
                .last()
                .is_none_or(|frame: &Conditional| frame.active);
            if trimmed.starts_with('#') {
                self.directive(
                    trimmed,
                    path,
                    line_number,
                    active,
                    &mut conditionals,
                    include_stack,
                    &mut output,
                )?;
            } else if active {
                let expanded = self.expand(trimmed, path, line_number)?;
                self.expanded_bytes = self
                    .expanded_bytes
                    .checked_add(expanded.len())
                    .filter(|value| *value <= self.options.max_expanded_bytes)
                    .ok_or_else(|| {
                        MolError::invalid(
                            "GROMACS expanded input exceeds the size limit".to_owned(),
                        )
                    })?;
                output.push(SourceLine {
                    text: expanded,
                    path: path.to_path_buf(),
                    line: line_number,
                    leap_reordering: self.macros.contains_key("_FF_AMBER_LEAP_ATOM_REORDERING"),
                });
            }
        }
        if !conditionals.is_empty() {
            return Err(self.error(
                path,
                conditionals
                    .last()
                    .map_or(line_count(&text), |_| line_count(&text)),
                "unterminated GROMACS preprocessor conditional",
            ));
        }
        include_stack.pop();
        Ok(output)
    }

    #[allow(clippy::too_many_arguments)]
    fn directive(
        &mut self,
        text: &str,
        path: &Path,
        line: usize,
        active: bool,
        conditionals: &mut Vec<Conditional>,
        include_stack: &mut Vec<PathBuf>,
        output: &mut Vec<SourceLine>,
    ) -> MolResult<()> {
        let mut parts = text[1..].trim().splitn(2, char::is_whitespace);
        let command = parts.next().unwrap_or("").to_ascii_lowercase();
        let argument = parts.next().unwrap_or("").trim();
        match command.as_str() {
            "include" => {
                if !active {
                    return Ok(());
                }
                let expanded = self.expand(argument, path, line)?;
                let include = parse_include(&expanded).ok_or_else(|| {
                    self.error(
                        path,
                        line,
                        "GROMACS include requires a quoted or angle path",
                    )
                })?;
                let include_path = self.resolve_include(path, &include)?;
                let nested =
                    self.process_file(&include_path, include_stack.len(), include_stack)?;
                output.extend(nested);
                Ok(())
            }
            "define" => {
                let (name, value) = parse_define(argument)
                    .ok_or_else(|| self.error(path, line, "invalid GROMACS #define"))?;
                if !is_identifier(name) {
                    return Err(self.error(path, line, "invalid GROMACS macro name"));
                }
                if name.contains('(') {
                    return Err(self.error(
                        path,
                        line,
                        "function-like GROMACS macros are unsupported",
                    ));
                }
                if active {
                    self.macros.insert(name.to_owned(), value.to_owned());
                }
                Ok(())
            }
            "undef" => {
                if argument.split_whitespace().count() != 1 {
                    return Err(self.error(path, line, "GROMACS #undef requires one macro name"));
                }
                if !is_identifier(argument) {
                    return Err(self.error(path, line, "invalid GROMACS macro name"));
                }
                if active {
                    self.macros.remove(argument);
                }
                Ok(())
            }
            "ifdef" | "ifndef" => {
                if argument.split_whitespace().count() != 1 {
                    return Err(self.error(
                        path,
                        line,
                        "GROMACS conditionals require one macro name",
                    ));
                }
                if !is_identifier(argument) {
                    return Err(self.error(path, line, "invalid GROMACS macro name"));
                }
                let parent_active = active;
                let defined = self.macros.contains_key(argument);
                let condition = if command == "ifdef" {
                    defined
                } else {
                    !defined
                };
                conditionals.push(Conditional {
                    parent_active,
                    condition,
                    active: parent_active && condition,
                    else_seen: false,
                });
                Ok(())
            }
            "else" => {
                if !argument.is_empty() {
                    return Err(self.error(path, line, "GROMACS #else takes no arguments"));
                }
                let frame = conditionals.last_mut().ok_or_else(|| {
                    self.error(path, line, "GROMACS #else without matching conditional")
                })?;
                if frame.else_seen {
                    return Err(self.error(path, line, "duplicate GROMACS #else"));
                }
                frame.else_seen = true;
                frame.active = frame.parent_active && !frame.condition;
                Ok(())
            }
            "endif" => {
                if !argument.is_empty() {
                    return Err(self.error(path, line, "GROMACS #endif takes no arguments"));
                }
                conditionals.pop().ok_or_else(|| {
                    self.error(path, line, "GROMACS #endif without matching conditional")
                })?;
                Ok(())
            }
            "if" => Err(self.error(
                path,
                line,
                "GROMACS #if expressions are unsupported; use #ifdef/#ifndef",
            )),
            _ => Err(self.error(
                path,
                line,
                format!("unsupported GROMACS directive #{command}"),
            )),
        }
    }

    fn expand(&self, text: &str, path: &Path, line: usize) -> MolResult<String> {
        self.expand_depth(text, path, line, 0)
    }

    fn expand_depth(
        &self,
        text: &str,
        path: &Path,
        line: usize,
        depth: usize,
    ) -> MolResult<String> {
        if depth > 32 {
            return Err(self.error(
                path,
                line,
                "GROMACS macro expansion is recursive or too deep",
            ));
        }
        let mut output = String::with_capacity(text.len());
        let mut chars = text.chars().peekable();
        let mut quote = None;
        while let Some(character) = chars.next() {
            if let Some(active_quote) = quote {
                output.push(character);
                if character == active_quote {
                    quote = None;
                }
                continue;
            }
            if matches!(character, '\'' | '"') {
                quote = Some(character);
                output.push(character);
                continue;
            }
            if !is_identifier_start(character) {
                output.push(character);
                continue;
            }
            let mut identifier = String::new();
            identifier.push(character);
            while chars
                .peek()
                .is_some_and(|value| is_identifier_continue(*value))
            {
                if let Some(next) = chars.next() {
                    identifier.push(next);
                }
            }
            if let Some(replacement) = self.macros.get(&identifier) {
                output.push_str(&self.expand_depth(replacement, path, line, depth + 1)?);
            } else {
                output.push_str(&identifier);
            }
        }
        Ok(output)
    }

    fn resolve_include(&self, current: &Path, include: &str) -> MolResult<PathBuf> {
        let relative = Path::new(include);
        if relative.is_absolute() {
            return Err(MolError::invalid(
                "absolute GROMACS include paths are unsupported",
            ));
        }
        let mut candidates = Vec::new();
        if let Some(parent) = current.parent() {
            candidates.push(parent.join(relative));
        }
        for root in &self.roots {
            candidates.push(root.join(relative));
        }
        for candidate in candidates {
            if let Ok(canonical) = fs::canonicalize(&candidate) {
                if canonical.is_file() {
                    self.require_under_root(&canonical)?;
                    return Ok(canonical);
                }
            }
        }
        Err(MolError::invalid(format!(
            "cannot resolve GROMACS include {include} from {}",
            current.display()
        )))
    }

    fn require_under_root(&self, path: &Path) -> MolResult<()> {
        if self.roots.iter().any(|root| path.starts_with(root)) {
            Ok(())
        } else {
            Err(MolError::invalid(format!(
                "GROMACS path escapes approved include roots: {}",
                path.display()
            )))
        }
    }

    fn error(&self, path: &Path, line: usize, message: impl Into<String>) -> MolError {
        MolError::diagnostic(
            Diagnostic::error(DiagnosticCode::InvalidData, message)
                .with_path(path.display().to_string())
                .with_text_position(line, 1)
                .with_field("gromacs"),
        )
    }
}

fn logical_lines(text: &str) -> MolResult<Vec<(usize, String)>> {
    let mut lines = Vec::new();
    let mut buffer = String::new();
    let mut start = 1;
    for (index, physical) in text.split_inclusive('\n').enumerate() {
        let number = index + 1;
        let mut line = physical.trim_end_matches(['\n', '\r']).to_owned();
        if buffer.is_empty() {
            start = number;
        }
        if line.ends_with('\\') {
            line.pop();
            buffer.push_str(&line);
            buffer.push(' ');
            continue;
        }
        buffer.push_str(&line);
        lines.push((start, std::mem::take(&mut buffer)));
    }
    if !buffer.is_empty() {
        lines.push((start, buffer));
    }
    Ok(lines)
}

fn strip_comment(line: &str) -> String {
    let mut quote = None;
    for (index, character) in line.char_indices() {
        if let Some(active_quote) = quote {
            if character == active_quote {
                quote = None;
            }
        } else if matches!(character, '\'' | '"') {
            quote = Some(character);
        } else if character == ';' {
            return line[..index].to_owned();
        }
    }
    line.to_owned()
}

fn parse_include(text: &str) -> Option<String> {
    let text = text.trim();
    if text.len() >= 2 && text.starts_with('"') && text.ends_with('"') {
        return Some(text[1..text.len() - 1].to_owned());
    }
    if text.len() >= 2 && text.starts_with('<') && text.ends_with('>') {
        return Some(text[1..text.len() - 1].to_owned());
    }
    None
}

fn parse_define(text: &str) -> Option<(&str, &str)> {
    let mut parts = text.splitn(2, char::is_whitespace);
    let name = parts.next()?;
    if name.is_empty() {
        return None;
    }
    Some((name, parts.next().unwrap_or("").trim()))
}

fn is_identifier_start(character: char) -> bool {
    character == '_' || character.is_ascii_alphabetic()
}

fn is_identifier_continue(character: char) -> bool {
    is_identifier_start(character) || character.is_ascii_digit()
}

fn is_identifier(value: &str) -> bool {
    let mut chars = value.chars();
    chars.next().is_some_and(is_identifier_start) && chars.all(is_identifier_continue)
}

fn line_count(text: &str) -> usize {
    text.lines().count().max(1)
}

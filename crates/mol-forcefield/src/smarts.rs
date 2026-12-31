//! The part of SMARTS that force-field rules use.

use mol_core::{atomic_number, MolError, MolResult, Structure};

use crate::chemistry::{ChemBond, ChemGraph};

#[derive(Debug, Clone, PartialEq)]
enum AtomTest {
    Any,
    Element(u8),
    /// Element with the aromaticity that the letter case states.
    Symbol(u8, bool),
    Aromatic(bool),
    /// Total connections; explicit ones are the same here.
    Connections(usize),
    Hydrogens(usize),
    Valence(usize),
    Charge(i32),
    InRing,
    SmallestRing(usize),
    RingBonds(usize),
    Recursive(Box<Pattern>),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BondTest {
    Any,
    /// Bond order, and not aromatic.
    Order(u8),
    Aromatic,
    Ring,
    /// No symbol between two atoms.
    SingleOrAromatic,
}

#[derive(Debug, Clone, PartialEq)]
enum Logic<T> {
    Test(T),
    Not(Box<Logic<T>>),
    All(Vec<Logic<T>>),
    Some(Vec<Logic<T>>),
}

impl<T> Logic<T> {
    fn holds(&self, test: &impl Fn(&T) -> bool) -> bool {
        match self {
            Self::Test(value) => test(value),
            Self::Not(inner) => !inner.holds(test),
            Self::All(parts) => parts.iter().all(|part| part.holds(test)),
            Self::Some(parts) => parts.iter().any(|part| part.holds(test)),
        }
    }
}

/// A connected SMARTS pattern whose tagged atoms are the ones it assigns.
#[derive(Debug, Clone, PartialEq)]
pub struct Pattern {
    text: String,
    atoms: Vec<Logic<AtomTest>>,
    /// Earlier atom, later atom, and test, ordered by the later atom.
    bonds: Vec<(usize, usize, Logic<BondTest>)>,
    /// Pattern atoms with the tags 1, 2, and so on.
    tagged: Vec<usize>,
}

impl Pattern {
    pub fn parse(text: &str) -> MolResult<Self> {
        let mut parser = Parser {
            text,
            bytes: text.as_bytes(),
            at: 0,
        };
        let pattern = parser.pattern()?;
        if parser.at != parser.bytes.len() {
            return Err(parser.error("unexpected character"));
        }
        Ok(pattern)
    }

    pub fn as_str(&self) -> &str {
        &self.text
    }

    pub fn tag_count(&self) -> usize {
        self.tagged.len()
    }

    /// Atoms at the tags, for every way the pattern fits. The structure needs
    /// elements, formal charges, and single, double, and triple bonds.
    pub fn find(&self, structure: &Structure) -> MolResult<Vec<Vec<usize>>> {
        let mut found = self.matches(&ChemGraph::new(structure)?);
        found.sort_unstable();
        found.dedup();
        Ok(found)
    }

    /// Atoms at the tags, for every way the pattern fits. May repeat.
    pub(crate) fn matches(&self, graph: &ChemGraph) -> Vec<Vec<usize>> {
        let mut found = Vec::new();
        for start in 0..graph.atoms.len() {
            self.search(graph, start, &mut |atoms| {
                found.push(self.tagged.iter().map(|atom| atoms[*atom]).collect());
                false
            });
        }
        found
    }

    fn fits_at(&self, graph: &ChemGraph, start: usize) -> bool {
        self.search(graph, start, &mut |_| true)
    }

    /// Calls `found` for every match whose first atom is `start`, until it
    /// returns true.
    fn search(
        &self,
        graph: &ChemGraph,
        start: usize,
        found: &mut impl FnMut(&[usize]) -> bool,
    ) -> bool {
        let mut atoms = Vec::with_capacity(self.atoms.len());
        self.accepts(graph, 0, start) && {
            atoms.push(start);
            self.extend(graph, &mut atoms, found)
        }
    }

    fn extend(
        &self,
        graph: &ChemGraph,
        atoms: &mut Vec<usize>,
        found: &mut impl FnMut(&[usize]) -> bool,
    ) -> bool {
        let next = atoms.len();
        if next == self.atoms.len() {
            return found(atoms);
        }
        let links = self.bonds.iter().filter(|(_, later, _)| *later == next);
        // Patterns are connected, so every later atom has a link.
        let Some((anchor, _, _)) = links.clone().next() else {
            return false;
        };
        for (candidate, _) in &graph.atoms[atoms[*anchor]].neighbors {
            let bonded = links.clone().all(|(earlier, _, test)| {
                graph
                    .bond_between(atoms[*earlier], *candidate)
                    .is_some_and(|bond| test.holds(&|test| bond_holds(*test, &graph.bonds[bond])))
            });
            if bonded && !atoms.contains(candidate) && self.accepts(graph, next, *candidate) {
                atoms.push(*candidate);
                if self.extend(graph, atoms, found) {
                    return true;
                }
                atoms.pop();
            }
        }
        false
    }

    fn accepts(&self, graph: &ChemGraph, pattern_atom: usize, atom: usize) -> bool {
        let info = &graph.atoms[atom];
        self.atoms[pattern_atom].holds(&|test| match test {
            AtomTest::Any => true,
            AtomTest::Element(element) => info.element == *element,
            AtomTest::Symbol(element, aromatic) => {
                info.element == *element && info.aromatic == *aromatic
            }
            AtomTest::Aromatic(aromatic) => info.aromatic == *aromatic,
            AtomTest::Connections(count) => info.neighbors.len() == *count,
            AtomTest::Hydrogens(count) => info.hydrogens == *count,
            AtomTest::Valence(valence) => info.valence == *valence,
            AtomTest::Charge(charge) => info.charge == *charge,
            AtomTest::InRing => info.ring_bonds > 0,
            AtomTest::SmallestRing(size) => info.smallest_ring == *size,
            AtomTest::RingBonds(count) => info.ring_bonds == *count,
            AtomTest::Recursive(pattern) => pattern.fits_at(graph, atom),
        })
    }
}

fn bond_holds(test: BondTest, bond: &ChemBond) -> bool {
    match test {
        BondTest::Any => true,
        BondTest::Order(order) => bond.order == order && !bond.aromatic,
        BondTest::Aromatic => bond.aromatic,
        BondTest::Ring => bond.in_ring,
        BondTest::SingleOrAromatic => bond.order == 1 || bond.aromatic,
    }
}

struct Parser<'a> {
    text: &'a str,
    bytes: &'a [u8],
    at: usize,
}

impl Parser<'_> {
    fn error(&self, message: &str) -> MolError {
        MolError::unsupported(format!(
            "SMARTS \"{}\", column {}: {message}",
            self.text,
            self.at + 1
        ))
    }

    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.at).copied()
    }

    fn take(&mut self, byte: u8) -> bool {
        let matches = self.peek() == Some(byte);
        self.at += usize::from(matches);
        matches
    }

    fn number(&mut self) -> MolResult<Option<usize>> {
        let start = self.at;
        while self.peek().is_some_and(|byte| byte.is_ascii_digit()) {
            self.at += 1;
        }
        if start == self.at {
            return Ok(None);
        }
        self.text[start..self.at]
            .parse()
            .map(Some)
            .map_err(|_| self.error("the number is too large"))
    }

    /// Reads until the end or a closing parenthesis.
    fn pattern(&mut self) -> MolResult<Pattern> {
        let start = self.at;
        let mut atoms = Vec::new();
        let mut bonds = Vec::<(usize, usize, Logic<BondTest>)>::new();
        let mut tags = Vec::<(usize, usize)>::new();
        let mut branches = Vec::new();
        let mut previous = None;
        let mut open = std::collections::BTreeMap::<usize, (usize, Option<Logic<BondTest>>)>::new();
        while let Some(byte) = self.peek() {
            match byte {
                b'(' => {
                    let atom = previous.ok_or_else(|| self.error("a branch needs an atom"))?;
                    branches.push(atom);
                    self.at += 1;
                }
                b')' => {
                    let Some(atom) = branches.pop() else {
                        break;
                    };
                    previous = Some(atom);
                    self.at += 1;
                }
                _ => {
                    let bond = self.bond()?;
                    if let Some(closure) = self.closure()? {
                        let atom = previous.ok_or_else(|| self.error("a ring needs an atom"))?;
                        match open.remove(&closure) {
                            None => {
                                open.insert(closure, (atom, bond));
                            }
                            Some((other, opened)) => {
                                let test = bond
                                    .or(opened)
                                    .unwrap_or(Logic::Test(BondTest::SingleOrAromatic));
                                bonds.push((other.min(atom), other.max(atom), test));
                            }
                        }
                        continue;
                    }
                    let (test, tag) = self.atom()?;
                    let atom = atoms.len();
                    atoms.push(test);
                    if let Some(tag) = tag {
                        tags.push((tag, atom));
                    }
                    match (previous, bond) {
                        (Some(other), bond) => bonds.push((
                            other,
                            atom,
                            bond.unwrap_or(Logic::Test(BondTest::SingleOrAromatic)),
                        )),
                        (None, None) => {}
                        (None, Some(_)) => {
                            return Err(self.error("a pattern cannot start with a bond"))
                        }
                    }
                    previous = Some(atom);
                }
            }
        }
        if atoms.is_empty() || !branches.is_empty() || !open.is_empty() {
            return Err(self.error("the pattern is incomplete"));
        }
        bonds.sort_by_key(|(_, later, _)| *later);
        tags.sort_unstable();
        if tags
            .iter()
            .enumerate()
            .any(|(index, (tag, _))| *tag != index + 1)
        {
            return Err(self.error("tags must count from 1 without gaps"));
        }
        Ok(Pattern {
            text: self.text[start..self.at].to_owned(),
            atoms,
            bonds,
            tagged: tags.into_iter().map(|(_, atom)| atom).collect(),
        })
    }

    fn closure(&mut self) -> MolResult<Option<usize>> {
        if self.take(b'%') {
            let digits = self.text.get(self.at..self.at + 2);
            let number = digits.and_then(|digits| digits.parse().ok());
            self.at += 2;
            return number
                .map(Some)
                .ok_or_else(|| self.error("% needs two digits"));
        }
        Ok(self.peek().filter(u8::is_ascii_digit).map(|digit| {
            self.at += 1;
            usize::from(digit - b'0')
        }))
    }

    /// Alternatives of the lowest precedence are joined by `;`, then `,`, then
    /// `&` or nothing.
    fn logic<T>(
        &mut self,
        test: &mut impl FnMut(&mut Self) -> MolResult<Option<T>>,
    ) -> MolResult<Option<Logic<T>>> {
        let mut low = Vec::new();
        loop {
            let mut either = Vec::new();
            loop {
                let mut both = Vec::new();
                loop {
                    let mut negated = false;
                    while self.take(b'!') {
                        negated = !negated;
                    }
                    match test(self)? {
                        Some(value) if negated => {
                            both.push(Logic::Not(Box::new(Logic::Test(value))));
                        }
                        Some(value) => both.push(Logic::Test(value)),
                        None if negated => return Err(self.error("! needs a test")),
                        None => break,
                    }
                    self.take(b'&');
                }
                if both.is_empty() {
                    if low.is_empty() && either.is_empty() {
                        return Ok(None);
                    }
                    return Err(self.error("a test is missing"));
                }
                either.push(join(both, Logic::All));
                if !self.take(b',') {
                    break;
                }
            }
            low.push(join(either, Logic::Some));
            if !self.take(b';') {
                break;
            }
        }
        Ok(Some(join(low, Logic::All)))
    }

    fn bond(&mut self) -> MolResult<Option<Logic<BondTest>>> {
        self.logic(&mut |parser| {
            let test = match parser.peek() {
                Some(b'-') => BondTest::Order(1),
                Some(b'=') => BondTest::Order(2),
                Some(b'#') => BondTest::Order(3),
                Some(b':') => BondTest::Aromatic,
                Some(b'~') => BondTest::Any,
                Some(b'@') => BondTest::Ring,
                Some(b'/' | b'\\') => return Err(parser.error("bond directions are not supported")),
                _ => return Ok(None),
            };
            parser.at += 1;
            Ok(Some(test))
        })
    }

    fn atom(&mut self) -> MolResult<(Logic<AtomTest>, Option<usize>)> {
        if !self.take(b'[') {
            let test = match self.peek() {
                Some(b'*') => AtomTest::Any,
                Some(b'a') => AtomTest::Aromatic(true),
                Some(b'A') => AtomTest::Aromatic(false),
                _ => {
                    return self
                        .organic_symbol()
                        .map(|test| (Logic::Test(test), None))
                        .ok_or_else(|| self.error("an atom is expected"))
                }
            };
            self.at += 1;
            return Ok((Logic::Test(test), None));
        }
        let mut first = true;
        let logic = self
            .logic(&mut |parser| {
                let at_start = std::mem::replace(&mut first, false);
                parser.atom_test(at_start)
            })?
            .ok_or_else(|| self.error("the atom has no tests"))?;
        let tag = if self.take(b':') {
            Some(
                self.number()?
                    .ok_or_else(|| self.error("a tag needs a number"))?,
            )
        } else {
            None
        };
        if !self.take(b']') {
            return Err(self.error("unknown atom test"));
        }
        Ok((logic, tag))
    }

    /// Symbols allowed without brackets.
    fn organic_symbol(&mut self) -> Option<AtomTest> {
        for (symbol, aromatic) in [
            ("Cl", false),
            ("Br", false),
            ("B", false),
            ("C", false),
            ("N", false),
            ("O", false),
            ("P", false),
            ("S", false),
            ("F", false),
            ("I", false),
            ("b", true),
            ("c", true),
            ("n", true),
            ("o", true),
            ("p", true),
            ("s", true),
        ] {
            if self.text[self.at..].starts_with(symbol) {
                self.at += symbol.len();
                return atomic_number(symbol).map(|element| AtomTest::Symbol(element, aromatic));
            }
        }
        None
    }

    fn atom_test(&mut self, first: bool) -> MolResult<Option<AtomTest>> {
        let Some(byte) = self.peek() else {
            return Err(self.error("the atom does not end"));
        };
        let start = self.at;
        self.at += 1;
        let test = match byte {
            b'*' => AtomTest::Any,
            b'#' => {
                let number = self.number()?.and_then(|number| u8::try_from(number).ok());
                AtomTest::Element(number.ok_or_else(|| self.error("# needs an atomic number"))?)
            }
            b'$' => {
                if !self.take(b'(') {
                    return Err(self.error("$ needs a pattern in parentheses"));
                }
                let pattern = self.pattern()?;
                if !self.take(b')') {
                    return Err(self.error("the inner pattern does not end"));
                }
                AtomTest::Recursive(Box::new(pattern))
            }
            b'+' | b'-' => {
                let sign = if byte == b'+' { 1 } else { -1 };
                let mut size = 1;
                if let Some(number) = self.number()? {
                    size = i32::try_from(number).map_err(|_| self.error("invalid charge"))?;
                } else {
                    while self.take(byte) {
                        size += 1;
                    }
                }
                AtomTest::Charge(sign * size)
            }
            b'X' | b'D' if !self.next_is(b"eysb") => {
                AtomTest::Connections(self.number()?.unwrap_or(1))
            }
            // A leading H without a count is the element.
            b'H' if first && self.next_is(b"]:+-;,&") => AtomTest::Element(1),
            b'H' if !self.next_is(b"efgos") => AtomTest::Hydrogens(self.number()?.unwrap_or(1)),
            b'v' => AtomTest::Valence(self.number()?.unwrap_or(1)),
            b'r' => match self.number()? {
                None => AtomTest::InRing,
                Some(size) => AtomTest::SmallestRing(size),
            },
            b'x' => match self.number()? {
                None => AtomTest::InRing,
                Some(count) => AtomTest::RingBonds(count),
            },
            b'R' if !self.next_is(b"abefghnu") => match self.number()? {
                None => AtomTest::InRing,
                Some(0) => AtomTest::RingBonds(0),
                Some(_) => return Err(self.error("ring counts are not supported")),
            },
            b'a' if !self.next_is(b"s") => AtomTest::Aromatic(true),
            b'A' if !self.next_is(b"cglmrstu") => AtomTest::Aromatic(false),
            b'@' => return Err(self.error("chirality is not supported")),
            byte if byte.is_ascii_uppercase() => {
                let two = self.text.get(start..start + 2).and_then(|symbol| {
                    symbol.as_bytes()[1]
                        .is_ascii_lowercase()
                        .then(|| atomic_number(symbol))
                        .flatten()
                });
                if let Some(element) = two {
                    self.at += 1;
                    AtomTest::Symbol(element, false)
                } else {
                    let element = atomic_number(&self.text[start..=start])
                        .ok_or_else(|| self.error("unknown element"))?;
                    AtomTest::Symbol(element, false)
                }
            }
            b'b' | b'c' | b'n' | b'o' | b'p' | b's' => {
                let element = atomic_number(&self.text[start..=start])
                    .ok_or_else(|| self.error("unknown element"))?;
                AtomTest::Symbol(element, true)
            }
            _ => {
                self.at = start;
                return Ok(None);
            }
        };
        Ok(Some(test))
    }

    fn next_is(&self, any: &[u8]) -> bool {
        self.peek().is_some_and(|byte| any.contains(&byte))
    }
}

fn join<T>(mut parts: Vec<Logic<T>>, combine: fn(Vec<Logic<T>>) -> Logic<T>) -> Logic<T> {
    if parts.len() == 1 {
        parts.remove(0)
    } else {
        combine(parts)
    }
}

//! Strongly typed index identifiers. Internal IDs are vector indexes.

use std::fmt;

use serde::{Deserialize, Serialize};

macro_rules! id_type {
    ($name:ident) => {
        #[derive(
            Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
        )]
        #[repr(transparent)]
        pub struct $name(pub u32);

        impl $name {
            pub const fn from_index(index: usize) -> Option<Self> {
                if index > u32::MAX as usize {
                    None
                } else {
                    Some(Self(index as u32))
                }
            }

            pub const fn from_raw(raw: u32) -> Self {
                Self(raw)
            }

            pub const fn index(self) -> usize {
                self.0 as usize
            }

            pub const fn raw(self) -> u32 {
                self.0
            }
        }

        impl fmt::Display for $name {
            fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
                write!(formatter, "{}", self.0)
            }
        }
    };
}

id_type!(AtomId);
id_type!(ResidueId);
id_type!(ChainId);
id_type!(BondId);

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ids_are_distinct_types_and_preserve_indexes() {
        let atom = AtomId::from_index(7).unwrap();
        let residue = ResidueId::from_index(7).unwrap();
        assert_eq!(atom.index(), 7);
        assert_eq!(residue.raw(), 7);
        assert!(AtomId::from_index(usize::MAX).is_none());
    }
}

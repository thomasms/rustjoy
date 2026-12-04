//! Tapes in memory.
//!
//! A [`Tape`] is the content of one NJOY tape: its mode (text or binary) and
//! its records. The bytes of a tape file are the bytes that gfortran writes:
//! for a text tape, each record and a newline; for a binary tape, each record
//! between two 4-byte little-endian length markers.
//!
//! A [`TapeStore`] holds the tapes that a run reads and writes, by file name
//! (`tape20`, ...). The modules never read or write files: they open units,
//! and the units get their records from the store and give them back when
//! they are closed. The `rustjoy` command gives the store a *source* that
//! reads a file from disk the first time a name is asked for, and at the end
//! it writes the tapes that changed to disk (see `main.rs`).
//!
//! The store behaves exactly as files on disk would: a unit that opens a
//! name gets the records that a file written at the last close would give
//! when read back, in the mode of the unit.

use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;

/// Text (formatted, a positive unit number in NJOY) or binary (unformatted,
/// a negative unit number).
#[derive(Clone, Copy, PartialEq, Eq, Debug, Hash)]
pub enum Mode {
    Text,
    Binary,
}

impl Mode {
    pub fn from_formatted(formatted: bool) -> Mode {
        if formatted {
            Mode::Text
        } else {
            Mode::Binary
        }
    }
}

/// The records of a tape. They are shared and copied only on a change, so a
/// tape given to a run is never changed by it.
pub type Records = Arc<Vec<Vec<u8>>>;

/// One tape: its mode and its records.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Tape {
    pub mode: Mode,
    pub records: Records,
}

impl Tape {
    /// An empty tape.
    pub fn new(mode: Mode) -> Tape {
        Tape { mode, records: Arc::new(Vec::new()) }
    }

    pub fn from_records(mode: Mode, records: Vec<Vec<u8>>) -> Tape {
        Tape { mode, records: Arc::new(records) }
    }

    /// The records of a file's bytes, read in the given mode, as gfortran
    /// reads them.
    pub fn from_bytes(mode: Mode, bytes: &[u8]) -> Tape {
        let mut recs = Vec::new();
        match mode {
            Mode::Text => {
                let mut start = 0;
                for (i, b) in bytes.iter().enumerate() {
                    if *b == b'\n' {
                        // libgfortran treats CR-LF as a record terminator
                        let end = if i > start && bytes[i - 1] == b'\r' { i - 1 } else { i };
                        recs.push(bytes[start..end].to_vec());
                        start = i + 1;
                    }
                }
                if start < bytes.len() {
                    recs.push(bytes[start..].to_vec());
                }
            }
            Mode::Binary => {
                let mut off = 0;
                while off + 4 <= bytes.len() {
                    let n = i32::from_le_bytes(bytes[off..off + 4].try_into().unwrap());
                    let n = n.unsigned_abs() as usize;
                    let rec = bytes[off + 4..off + 4 + n].to_vec();
                    recs.push(rec);
                    off += 8 + n;
                }
            }
        }
        Tape::from_records(mode, recs)
    }

    /// The bytes of the file that gfortran would write for this tape.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = Vec::new();
        for r in self.records.iter() {
            match self.mode {
                Mode::Text => {
                    out.extend_from_slice(r);
                    out.push(b'\n');
                }
                Mode::Binary => {
                    let n = (r.len() as i32).to_le_bytes();
                    out.extend_from_slice(&n);
                    out.extend_from_slice(r);
                    out.extend_from_slice(&n);
                }
            }
        }
        out
    }

    pub fn from_file(path: impl AsRef<Path>, mode: Mode) -> std::io::Result<Tape> {
        Ok(Tape::from_bytes(mode, &std::fs::read(path)?))
    }

    pub fn to_file(&self, path: impl AsRef<Path>) -> std::io::Result<()> {
        std::fs::write(path, self.to_bytes())
    }

    /// True when the file bytes of this tape, read back in its own mode,
    /// give the same records. Always true for a binary tape. A text record
    /// that holds a newline, or ends with a carriage return, reads back
    /// differently.
    fn reads_back_same(&self) -> bool {
        match self.mode {
            Mode::Binary => true,
            Mode::Text => !self.records.iter().any(|r| r.last() == Some(&b'\r') || r.contains(&b'\n')),
        }
    }

    /// The records that a unit of the given mode reads from the file of this
    /// tape.
    fn read_as(&self, mode: Mode, same: bool) -> Records {
        if mode == self.mode && same {
            Arc::clone(&self.records)
        } else {
            Tape::from_bytes(mode, &self.to_bytes()).records
        }
    }
}

/// What the store knows about a name.
#[derive(Clone, Debug)]
enum Entry {
    Tape {
        tape: Tape,
        /// written in this run (by the close of a unit, or at the end)
        written: bool,
        /// deleted in this run before it was written: the file is deleted
        /// before it is written (it is not written through a link)
        replaced: bool,
        /// `tape.reads_back_same()`, computed once
        same: bool,
    },
    /// deleted in this run (an output tape is deleted before it is opened)
    Removed,
}

/// A function that gives the bytes of a file by name, or None if there is no
/// such file.
pub type Source = Box<dyn Fn(&str) -> Option<Vec<u8>> + Send + Sync>;

/// The tapes of one run, by file name.
#[derive(Default)]
pub struct TapeStore {
    entries: BTreeMap<String, Entry>,
    source: Option<Source>,
}

impl TapeStore {
    /// A store with no tapes and no source.
    pub fn new() -> TapeStore {
        TapeStore::default()
    }

    /// A store that asks `source` for a name that it does not hold.
    pub fn with_source(source: Source) -> TapeStore {
        TapeStore { entries: BTreeMap::new(), source: Some(source) }
    }

    /// Give the run a tape (an input tape).
    pub fn insert(&mut self, name: &str, tape: Tape) {
        let same = tape.reads_back_same();
        self.entries.insert(name.to_string(), Entry::Tape { tape, written: false, replaced: false, same });
    }

    /// The records that a unit of the given mode reads when it opens `name`,
    /// or None if there is no such tape.
    pub fn read(&self, name: &str, mode: Mode) -> Option<Records> {
        match self.entries.get(name) {
            Some(Entry::Tape { tape, same, .. }) => Some(tape.read_as(mode, *same)),
            Some(Entry::Removed) => None,
            None => {
                let src = self.source.as_ref()?;
                src(name).map(|b| Tape::from_bytes(mode, &b).records)
            }
        }
    }

    /// Store the records of a unit (the unit is closed or the run ends).
    pub fn write(&mut self, name: &str, mode: Mode, records: Records) {
        let tape = Tape { mode, records };
        let same = tape.reads_back_same();
        let replaced = match self.entries.get(name) {
            Some(Entry::Removed) => true,
            Some(Entry::Tape { replaced, .. }) => *replaced,
            None => false,
        };
        self.entries.insert(name.to_string(), Entry::Tape { tape, written: true, replaced, same });
    }

    /// Delete a tape (as a file is deleted). No effect if there is none.
    pub fn remove(&mut self, name: &str) {
        self.entries.insert(name.to_string(), Entry::Removed);
    }

    /// The tape of this name, if the store holds it.
    pub fn get(&self, name: &str) -> Option<&Tape> {
        match self.entries.get(name) {
            Some(Entry::Tape { tape, .. }) => Some(tape),
            _ => None,
        }
    }

    /// The changes of this run, in name order: `Some(tape)` for a tape that
    /// was written, `None` for a tape that was deleted and not written
    /// again.
    pub fn changes(&self) -> impl Iterator<Item = (&str, Option<&Tape>)> {
        self.changes_full().map(|(k, t, _)| (k, t))
    }

    /// As `changes`, with the `replaced` flag of each written tape.
    fn changes_full(&self) -> impl Iterator<Item = (&str, Option<&Tape>, bool)> {
        self.entries.iter().filter_map(|(k, e)| match e {
            Entry::Tape { tape, written: true, replaced, .. } => Some((k.as_str(), Some(tape), *replaced)),
            Entry::Tape { written: false, .. } => None,
            Entry::Removed => Some((k.as_str(), None, true)),
        })
    }

    /// Write the changes to files in `dir`: write the tapes that were
    /// written, and delete the files of the tapes that were deleted.
    pub fn write_changes_to(&self, dir: &Path) {
        for (name, t, replaced) in self.changes_full() {
            let p = dir.join(name);
            if replaced {
                let _ = std::fs::remove_file(&p);
            }
            match t {
                Some(t) => {
                    if let Err(e) = t.to_file(&p) {
                        eprintln!("cannot write {}: {}", p.display(), e);
                    }
                }
                None => {}
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bytes_round_trip() {
        let t = Tape::from_records(Mode::Binary, vec![vec![1, 2, 3], vec![], vec![9; 10]]);
        assert_eq!(Tape::from_bytes(Mode::Binary, &t.to_bytes()), t);
        let t = Tape::from_records(Mode::Text, vec![b"abc".to_vec(), b"".to_vec(), b" x ".to_vec()]);
        assert_eq!(t.to_bytes(), b"abc\n\n x \n");
        assert_eq!(Tape::from_bytes(Mode::Text, &t.to_bytes()), t);
    }

    #[test]
    fn text_read_back_is_as_from_a_file() {
        let t = Tape::from_records(Mode::Text, vec![b"a\nb".to_vec(), b"c\r".to_vec()]);
        let mut s = TapeStore::new();
        s.write("tape20", Mode::Text, t.records.clone());
        let r = s.read("tape20", Mode::Text).unwrap();
        assert_eq!(*r, Tape::from_bytes(Mode::Text, &t.to_bytes()).records.to_vec());
        assert_eq!(r.len(), 3);
    }

    #[test]
    fn other_mode_reads_the_file_bytes() {
        // a text record that is also a binary record of one byte
        let t = Tape::from_records(Mode::Text, vec![b"\x01\0\0\0A\x01\0\0".to_vec()]);
        let mut s = TapeStore::new();
        s.write("tape20", Mode::Text, t.records.clone());
        let r = s.read("tape20", Mode::Binary).unwrap();
        assert_eq!(*r, vec![b"A".to_vec()]);
    }

    #[test]
    fn removed_hides_the_source() {
        let mut s = TapeStore::with_source(Box::new(|_| Some(b"x\n".to_vec())));
        assert!(s.read("tape20", Mode::Text).is_some());
        s.remove("tape20");
        assert!(s.read("tape20", Mode::Text).is_none());
        assert_eq!(s.changes().collect::<Vec<_>>(), vec![("tape20", None)]);
    }
}

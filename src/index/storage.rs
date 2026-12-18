// ------------------
// 1. std
// ------------------
use std::{
    fs::File,
    io::{self, BufWriter, Read, Write},
};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
// (none)

/// Read the entire fixed prefix before validating the format-specific header.
pub(crate) fn read_prefix<const N: usize>(input: &mut impl Read) -> io::Result<[u8; N]> {
    let mut magic = [0; N];
    input.read_exact(&mut magic)?;
    Ok(magic)
}

pub(crate) fn finish(out: &mut BufWriter<File>) -> io::Result<()> {
    out.flush()?;
    out.get_ref().sync_all()
}

pub(crate) fn write_u16s(out: &mut impl Write, words: &[u16]) -> io::Result<()> {
    let mut bytes = [0u8; 16384];
    for chunk in words.chunks(bytes.len() / 2) {
        for (word, dst) in chunk.iter().zip(bytes.chunks_exact_mut(2)) {
            dst.copy_from_slice(&word.to_le_bytes());
        }
        out.write_all(&bytes[..chunk.len() * 2])?;
    }
    Ok(())
}

pub(crate) fn write_words(
    out: &mut impl Write,
    words: impl Iterator<Item = u32>,
) -> io::Result<()> {
    let mut bytes = Vec::with_capacity(65536);
    for word in words {
        bytes.extend_from_slice(&word.to_le_bytes());
        if bytes.len() == bytes.capacity() {
            out.write_all(&bytes)?;
            bytes.clear();
        }
    }
    out.write_all(&bytes)
}

pub(crate) fn read_words(
    input: &mut impl Read,
    mut count: usize,
    mut visit: impl FnMut(u32),
) -> io::Result<()> {
    let mut bytes = vec![0u8; 65536];
    while count > 0 {
        let items = count.min(bytes.len() / 4);
        let chunk = &mut bytes[..items * 4];
        input.read_exact(chunk)?;
        for word in chunk.chunks_exact(4) {
            visit(u32::from_le_bytes(
                word.try_into().expect("chunk is 4 bytes"),
            ));
        }
        count -= items;
    }
    Ok(())
}

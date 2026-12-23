//! Binary output/restart for the scalar 1-D AMR hierarchy.
//! No implicit synchronization: output is observational only.
//!
//! Little-endian format (AMR1DB01, version 1):
//!   [8]u8 magic, u32 version, f64 time, u64 r, u64 nlevels
//!   base grid: f64 x0, f64 dx, u64 nx
//!   for each level in order:
//!     u64 level_id, f64 x0, f64 dx, u64 nx
//!     nx records: u8 state_tag, f64 u (9 bytes, no padding)
//!   tags: 0 EMPTY, 1 ACTIVE, 2 COVERED, 3 GHOST
//! Cell center x = x0 + (i+0.5)*dx. All raw values are saved, including
//! EMPTY and GHOST. Mask by state_tag when plotting. After a solver step,
//! GHOST belongs to the last RHS stage, COVERED is the final RK predictor.
//! Restart restores the exact raw hierarchy; next Solver::step syncs it.
//! This is not compatible with the old 2-D RH3TBIN1 format.

use crate::field::{Field, GridInfo};
use crate::state::{CellSate, State};
use std::fs::{self, File};
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

const MAGIC: [u8; 8] = *b"AMR1DB01";
const VERSION: u32 = 1;
const BUFFER: usize = 1024 * 1024;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

fn tag(s: &CellSate) -> u8 {
    match s {
        CellSate::EMPTY => 0,
        CellSate::ACTIVE => 1,
        CellSate::COVERED => 2,
        CellSate::GHOST => 3,
    }
}

fn write_grid(w: &mut impl Write, g: &GridInfo) -> io::Result<()> {
    w.write_all(&g.x0.to_le_bytes())?;
    w.write_all(&g.dx.to_le_bytes())?;
    w.write_all(&(g.nx as u64).to_le_bytes())
}

fn read_bytes<const N: usize>(r: &mut impl Read) -> io::Result<[u8; N]> {
    let mut bytes = [0u8; N];
    r.read_exact(&mut bytes)?;
    Ok(bytes)
}

fn read_u64(r: &mut impl Read) -> io::Result<u64> {
    Ok(u64::from_le_bytes(read_bytes(r)?))
}

fn read_f64(r: &mut impl Read) -> io::Result<f64> {
    Ok(f64::from_le_bytes(read_bytes(r)?))
}

fn check_grid(r: &mut impl Read, g: &GridInfo) -> io::Result<()> {
    let x0 = read_f64(r)?;
    let dx = read_f64(r)?;
    let nx = read_u64(r)?;
    if x0.to_bits() != g.x0.to_bits() || dx.to_bits() != g.dx.to_bits() || nx != g.nx as u64 {
        return Err(invalid("restart grid mismatch"));
    }
    Ok(())
}

/// Save under data/ (same convention as the old I/O module).
pub fn save_data(u: &Field, filename: &str, time: f64) -> io::Result<()> {
    fs::create_dir_all("data")?;
    save_data_to(u, Path::new("data").join(filename), time)
}

/// Buffered output, publish via same-directory rename after successful flush.
/// One writer per output path; does not create the parent directory.
pub fn save_data_to(u: &Field, path: impl AsRef<Path>, time: f64) -> io::Result<()> {
    if !time.is_finite() {
        return Err(invalid("non-finite output time"));
    }
    for level in &u.levels {
        if level.len() != level.state.len() || level.len() != level.grid_info.nx {
            return Err(invalid("level grid/state/value length mismatch"));
        }
        for (s, v) in level.state.iter().zip(&level.value) {
            if matches!(s, CellSate::ACTIVE | CellSate::COVERED) && !v.u.is_finite() {
                return Err(invalid("non-finite evolved value"));
            }
        }
    }
    let path = path.as_ref();
    let mut tmp = path.as_os_str().to_os_string();
    tmp.push(".tmp");
    let tmp = PathBuf::from(tmp);
    let result = (|| -> io::Result<()> {
        let mut w = BufWriter::with_capacity(BUFFER, File::create(&tmp)?);
        w.write_all(&MAGIC)?;
        w.write_all(&VERSION.to_le_bytes())?;
        w.write_all(&time.to_le_bytes())?;
        w.write_all(&(u.r as u64).to_le_bytes())?;
        w.write_all(&(u.levels.len() as u64).to_le_bytes())?;
        write_grid(&mut w, &u.grid_info)?;
        for level in &u.levels {
            w.write_all(&(level.level as u64).to_le_bytes())?;
            write_grid(&mut w, &level.grid_info)?;
            for (s, v) in level.state.iter().zip(&level.value) {
                w.write_all(&[tag(s)])?;
                w.write_all(&v.u.to_le_bytes())?;
            }
        }
        w.flush()?;
        drop(w);
        // Do not remove the destination first: preserve atomic replacement
        // on filesystems that support it (e.g. Unix local filesystems).
        fs::rename(&tmp, path)
    })();
    if result.is_err() {
        let _ = fs::remove_file(&tmp);
    }
    result
}

/// Load values into an already labeled Field of identical static topology.
/// Returns the stored physical time. No synchronization or topology mutation.
/// The destination is not changed unless the entire file validates.
pub fn load_data(u: &mut Field, path: impl AsRef<Path>) -> io::Result<f64> {
    let mut r = BufReader::with_capacity(BUFFER, File::open(path)?);
    if read_bytes::<8>(&mut r)? != MAGIC {
        return Err(invalid("wrong AMR magic"));
    }
    if u32::from_le_bytes(read_bytes(&mut r)?) != VERSION {
        return Err(invalid("unsupported AMR file version"));
    }
    let time = read_f64(&mut r)?;
    if !time.is_finite() {
        return Err(invalid("non-finite restart time"));
    }
    if read_u64(&mut r)? != u.r as u64 || read_u64(&mut r)? != u.levels.len() as u64 {
        return Err(invalid("restart hierarchy mismatch"));
    }
    check_grid(&mut r, &u.grid_info)?;
    let mut all_values = Vec::with_capacity(u.levels.len());
    for level in &u.levels {
        if read_u64(&mut r)? != level.level as u64 {
            return Err(invalid("restart level mismatch"));
        }
        check_grid(&mut r, &level.grid_info)?;
        if level.len() != level.state.len() || level.len() != level.grid_info.nx {
            return Err(invalid("destination level length mismatch"));
        }
        let mut values = Vec::with_capacity(level.len());
        for (i, s) in level.state.iter().enumerate() {
            let stored_tag = read_bytes::<1>(&mut r)?[0];
            if stored_tag != tag(s) {
                return Err(invalid(format!(
                    "restart topology mismatch: level {}, cell {}",
                    level.level, i
                )));
            }
            let value = read_f64(&mut r)?;
            if matches!(s, CellSate::ACTIVE | CellSate::COVERED) && !value.is_finite() {
                return Err(invalid(format!(
                    "non-finite restart value: level {}, cell {}",
                    level.level, i
                )));
            }
            values.push(State::from_f64(value));
        }
        all_values.push(values);
    }
    let mut extra = [0u8; 1];
    if r.read(&mut extra)? != 0 {
        return Err(invalid("unexpected trailing data"));
    }
    for (level, values) in u.levels.iter_mut().zip(all_values) {
        level.value = values;
    }
    Ok(time)
}

pub fn clear_data_folder() -> std::io::Result<()> {
    use std::fs;
    use std::path::Path;

    let path = Path::new("data");

    // Create the directory if it does not exist.
    fs::create_dir_all(path)?;

    // Remove previous simulation frames.
    for entry in fs::read_dir(path)? {
        let entry = entry?;
        let filename = entry.file_name();
        let name = filename.to_string_lossy();

        if entry.file_type()?.is_file()
            && name.starts_with("frame_")
            && (name.ends_with(".bin") || name.ends_with(".bin.tmp"))
        {
            fs::remove_file(entry.path())?;
        }
    }

    println!("Previous simulation data cleared.");

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn binary_round_trip() -> io::Result<()> {
        let mut u = Field::new(1, GridInfo::new(-1.0, 0.25, 8), 2);
        for i in 0..8 {
            u.levels[0].state[i] = CellSate::ACTIVE;
            u.levels[0].value[i] = State::from_f64(i as f64 + 0.125);
        }
        let path = std::env::temp_dir().join(format!("amr1d-roundtrip-{}.bin", std::process::id()));
        save_data_to(&u, &path, 0.375)?;
        for v in &mut u.levels[0].value {
            *v = State::from_f64(0.0);
        }
        let result = load_data(&mut u, &path);
        fs::remove_file(&path)?;
        assert_eq!(result?, 0.375);
        for i in 0..8 {
            assert_eq!(u.levels[0].value[i].u, i as f64 + 0.125);
        }
        Ok(())
    }
}

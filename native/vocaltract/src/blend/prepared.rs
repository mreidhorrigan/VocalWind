/*! Native VocalWind preparation. The speaker blend and its fitted
vowels precede the individual anatomy, folds, lyrics and motion. Two
singers with the very same input blend can share just that first stage.
A lock for each blend makes concurrent identical requests pay once.
Cache failures fall back to the ordinary fit. */
use super::{fnv, BroughtBefore, Made, Sung, Voices, FNV_START};
use std::{
    fs::{self, File},
    io::{self, Write},
    path::{Path, PathBuf},
};

type Body = (String, Made);

fn add(hash: u64, bytes: &[u8]) -> u64 {
    fnv(fnv(hash, &(bytes.len() as u64).to_le_bytes()), bytes)
}

fn fingerprint(hash: u64, file: &Path) -> io::Result<u64> {
    let hash = add(hash, file.as_os_str().as_encoded_bytes());
    match fs::read(file) {
        Ok(bytes) => Ok(add(add(hash, b"present"), &bytes)),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(add(hash, b"absent")),
        Err(e) => Err(e),
    }
}

fn tree(mut hash: u64, folder: &Path) -> io::Result<u64> {
    let mut files = fs::read_dir(folder)?
        .map(|entry| entry.map(|e| e.path()))
        .collect::<io::Result<Vec<_>>>()?;
    files.sort();
    for file in files {
        if file.is_symlink() && file.is_dir() {
            return Err(io::Error::other("indirect configuration directory"));
        }
        hash = if file.is_dir() {
            tree(hash, &file)?
        } else {
            fingerprint(hash, &file)?
        };
    }
    Ok(hash)
}

/** The folders a body is prepared from: the engine's own, and the
languages read in place of those built in, where some are given. */
fn folders(home: &Path, languages: Option<PathBuf>) -> Vec<PathBuf> {
    ["voices", "languages", "acoustics"].iter().map(|folder| home.join(folder)).chain(languages).collect()
}

/** A language may consult speakers other than the ones mixed. Include
the full inventory, learned extensions and any missing optional files. */
fn inputs(voices: &Voices, synthesis: &str, asked: &str, sung: &Sung, streaming: bool) -> io::Result<u64> {
    let mut key = add(FNV_START, &fs::read(std::env::current_exe()?)?);
    key = add(add(key, asked.as_bytes()), format!("{sung:?}{streaming}").as_bytes());
    let home = Path::new(crate::home());
    for folder in folders(home, crate::inventory::languages_instead()) {
        key = tree(key, &folder)?;
    }
    let speakers = Path::new(synthesis).join(&voices.folder);
    for speaker in voices.speakers.values() {
        key = fingerprint(key, &speakers.join(&speaker.file))?;
        for learned in &speaker.learned {
            key = fingerprint(key, &home.join(learned))?;
        }
    }
    Ok(key)
}

fn read(file: &Path, key: u64) -> Option<Body> {
    let bytes = fs::read(file).ok()?;
    let (sum, body) = bytes.split_at_checked(size_of::<u64>())?;
    if sum != add(key, body).to_le_bytes() {
        return None;
    }
    serde_json::from_slice(body).ok()
}

fn save(file: &Path, key: u64, body: &Body) -> io::Result<()> {
    let bytes = serde_json::to_vec(body)?;
    let temporary = file.with_extension(format!("{}.tmp", std::process::id()));
    let mut next = File::create(&temporary)?;
    next.write_all(&add(key, &bytes).to_le_bytes())?;
    next.write_all(&bytes)?;
    drop(next);
    fs::rename(temporary, file)
}

fn locked(folder: &Path, key: u64) -> io::Result<(PathBuf, File)> {
    fs::create_dir_all(folder)?;
    let file = folder.join(format!("{key:016x}.json"));
    let guard = File::options()
        .create(true)
        .truncate(false)
        .write(true)
        .open(file.with_extension("lock"))?;
    guard.lock()?;
    Ok((file, guard))
}

fn cached(
    folder: &Path,
    key: u64,
    valid: impl FnOnce() -> bool,
    make: impl FnOnce() -> Result<Body, String>,
) -> Result<Body, String> {
    let Ok((file, _guard)) = locked(folder, key) else {
        return make();
    };
    if let Some(body) = read(&file, key) {
        return Ok(body);
    }
    let body = make()?;
    if valid() && read(&file, key).is_none() {
        let _ = save(&file, key, &body);
    }
    Ok(body)
}

pub fn body(
    voices: &Voices,
    synthesis: &str,
    asked: &str,
    sung: Option<&Sung>,
    streaming: bool,
) -> Result<Body, String> {
    let make = || voices.prepare(synthesis, asked, sung, streaming);
    let (Some(sung), Some(file)) = (sung, BroughtBefore::file()) else {
        return make();
    };
    let Ok(key) = inputs(voices, synthesis, asked, sung, streaming) else {
        return make();
    };
    let folder = file.with_extension("blends");
    cached(
        &folder,
        key,
        || inputs(voices, synthesis, asked, sung, streaming).ok() == Some(key),
        make,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};

    #[test]
    fn repeated_shapes_have_one_worker_even_on_a_first_run() {
        let empty = BroughtBefore {
            file: None,
            kept: Default::default(),
            batches: Default::default(),
            given: 0,
        };
        assert_eq!(
            empty.missing(&[vec![55, 10, 55], vec![], vec![10, 80]]),
            [(0, 0), (0, 1), (2, 1)]
        );
    }

    /// Languages given in place of those built in are among what a body is told apart by.
    #[test]
    fn languages_given_instead_are_told_apart() {
        let home = Path::new(crate::home());
        let given = PathBuf::from("instead");
        let of = |languages| folders(home, languages);
        assert!(of(Some(given.clone())).contains(&given) && of(Some(given)).starts_with(&of(None)));
    }

    #[test]
    fn one_preparation_and_separate_fits_after_a_change_or_corruption() {
        let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap();
        let folder = std::env::current_exe().unwrap().with_file_name(format!("singers-{}-{}", std::process::id(), now.as_nanos()));
        let count = AtomicUsize::new(0);
        let mut made = Made::default();
        made.missed
            .entry("soprano".into())
            .or_default()
            .insert("a".into(), vec![f64::EPSILON, 0.12345678901234566]);
        let run = |key| {
            cached(
                &folder,
                key,
                || true,
                || {
                    count.fetch_add(1, Ordering::SeqCst);
                    Ok(("<speaker/>".into(), made.clone()))
                },
            )
            .unwrap()
        };
        std::thread::scope(|scope| {
            let one = scope.spawn(|| run(1));
            let two = run(1);
            assert_eq!(one.join().unwrap(), two);
        });
        assert_eq!(count.load(Ordering::SeqCst), 1);
        assert_eq!(run(2).1, made);
        let file = folder.join(format!("{:016x}.json", 1));
        fs::write(file, b"broken").unwrap();
        assert_eq!(run(1).1, made);
        assert_eq!(count.load(Ordering::SeqCst), 3);
        fs::remove_dir_all(folder).unwrap();
    }
}

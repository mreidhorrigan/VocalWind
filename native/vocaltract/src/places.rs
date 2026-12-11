/*
    The trunk's places, found by their names in `scripts/lib/places.json` as `scripts/lib/places.mjs` `place` finds them
    (Python: `render/synthesis/workers/places.py` `place`), never by their paths, so that a place moves by its path in
    places.json alone (.claude/CLAUDE.md, "Nothing loose at the trunk's top"). In a session's folder beside the trunk's
    (branches/<topic>/, scripts/branches.mjs) a linked place is the trunk's own, and a place the folder does not hold is
    the trunk's too; a place it holds, its own. For the tools and tests that read what the trunk Mac keeps (the corpora,
    the downloads); a page's engine has no places. */

use std::path::{Path, PathBuf};

/// This checkout's top: the folder that holds web-musebots/, of which this crate is native/vocaltract.
fn checkout() -> PathBuf {
    let crate_dir = Path::new(crate::home());
    let top = crate_dir.parent().and_then(Path::parent).and_then(Path::parent);
    top.map(Path::to_path_buf).unwrap_or_else(|| crate_dir.to_path_buf())
}

/// The register of places, beside the rest of web-musebots' code.
fn register() -> PathBuf {
    Path::new(crate::home()).join("../../scripts/lib/places.json")
}

/**
    The trunk's top: the checkout's, or, where it is a worktree of the trunk (its .git a file naming
    <trunk>/.git/worktrees/<name>), the trunk's. */
fn trunk_of(root: &Path) -> PathBuf {
    let git = root.join(".git");
    let named = std::fs::read_to_string(&git)
        .ok()
        .filter(|_| git.is_file())
        .and_then(|text| text.lines().find_map(|line| line.strip_prefix("gitdir:").map(|at| root.join(at.trim()))));
    let Some(at) = named else { return root.to_path_buf() };
    let worktrees = at.parent();
    let dot_git = worktrees.and_then(Path::parent);
    let is_worktree = worktrees.and_then(Path::file_name) == Some("worktrees".as_ref())
        && dot_git.and_then(Path::file_name) == Some(".git".as_ref());
    match dot_git.and_then(Path::parent) {
        Some(trunk) if is_worktree => trunk.to_path_buf(),
        _ => root.to_path_buf(),
    }
}

/// A place's folder, or a path within it: `place("research-downloads", &["voice", "speech2vocaltract"])`.
/*
    (A linked place whose register this checkout has not yet merged keeps its link at the old path, the trunk's place
    gone from there: the link, then.) */
pub fn place(name: &str, parts: &[&str]) -> Result<PathBuf, String> {
    let file = register();
    let text = std::fs::read_to_string(&file).map_err(|e| format!("{}: {e}", file.display()))?;
    let json: serde_json::Value = serde_json::from_str(&text).map_err(|e| format!("{}: {e}", file.display()))?;
    let entry = &json["places"][name];
    let path = entry["path"].as_str().ok_or_else(|| format!("no place named {name} in {}", file.display()))?;
    let linked = entry["linked"].as_bool().unwrap_or(false);
    let (checkout, trunk) = {
        let top = checkout();
        let trunk = trunk_of(&top);
        (top, trunk)
    };
    let (own, trunks) = (checkout.join(path), trunk.join(path));
    let at = if trunk == checkout || !(trunks.exists() && (linked || !own.exists())) { own } else { trunks };
    Ok(parts.iter().fold(at, |at, part| at.join(part)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_place_is_found_by_its_name() {
        let here = place("web-musebots", &["native", "vocaltract"]).unwrap();
        assert_eq!(here.canonicalize().unwrap(), Path::new(crate::home()).canonicalize().unwrap());
        let downloads = place("research-downloads", &["voice"]).unwrap();
        assert!(downloads.ends_with("voice"), "{}", downloads.display());
        assert!(place("no such place", &[]).is_err());
    }
}

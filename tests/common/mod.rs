use std::path::{Path, PathBuf};

/// Look for the supplied MD fixtures under assets/ or in their original location.
pub fn asset(name: &str) -> PathBuf {
    let path = Path::new("assets").join(name);
    if path.is_file() {
        path
    } else {
        PathBuf::from(name)
    }
}

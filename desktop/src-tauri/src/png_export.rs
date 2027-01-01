//! Accept a binary canvas blob over Tauri IPC. Only the native dialog chooses
//! the destination, including overwrite confirmation on an existing file.
use std::{fs, io};
use tauri::ipc::{InvokeBody, Request};
use tauri_plugin_dialog::DialogExt;

fn png_bytes(body: &InvokeBody) -> Result<&[u8], String> {
    let InvokeBody::Raw(bytes) = body else {
        return Err("Expected a binary PNG export".into());
    };
    if bytes.len() < 45
        || !bytes.starts_with(b"\x89PNG\r\n\x1a\n\0\0\0\rIHDR")
        || !bytes.ends_with(b"\0\0\0\0IEND\xaeB\x60\x82")
    {
        return Err("Invalid or incomplete PNG export".into());
    }
    Ok(bytes)
}

#[tauri::command]
pub async fn save_png_export(
    app: tauri::AppHandle,
    request: Request<'_>,
) -> Result<Option<String>, String> {
    let bytes = png_bytes(request.body())?.to_vec();
    crate::blocking(move || {
        let choice = app
            .dialog()
            .file()
            .set_file_name("OpenExplicit.png")
            .add_filter("PNG", &["png"])
            .blocking_save_file();
        let Some(file) = choice else { return Ok(None) };
        let path = file.into_path().map_err(io::Error::other)?;
        fs::write(&path, bytes)?;
        Ok(Some(path.to_string_lossy().into_owned()))
    })
    .await
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn binary_png_round_trip_and_truncated_request() {
        let png = include_bytes!("../icons/32x32.png");
        let body = InvokeBody::Raw(png.to_vec());
        assert_eq!(png_bytes(&body).unwrap(), png);
        assert!(png_bytes(&InvokeBody::Raw(png[..png.len() - 1].to_vec())).is_err());
        assert!(png_bytes(&InvokeBody::default()).is_err());
    }
}

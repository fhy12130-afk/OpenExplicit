"""Collect the current platform's Tauri installers and matching portable sidecars."""
import os
from pathlib import Path
import shutil
import tarfile
import zipfile


def package(platform, tag):
    native = Path("desktop/src-tauri")
    resources = native / "resources"
    build = native / "target/release"
    output = Path("release")
    output.mkdir(exist_ok=True)
    base = f"OpenExplicit-{tag}-{platform}"
    installers = {
        "windows-x64": ["msi"],
        "linux-x64": ["AppImage", "deb"],
        "macos-arm64": ["dmg"],
    }
    for ext in installers[platform]:
        matches = list((build / "bundle" / ext.lower()).glob(f"*.{ext}"))
        if len(matches) != 1:
            raise RuntimeError(f"Expected one {ext} installer, found {matches}")
        shutil.copy2(matches[0], output / f"{base}.{ext}")

    files = [Path("LICENSE"), Path("README.md"), Path("README.en.md")]
    if platform == "windows-x64":
        plugin = resources / "openexplicit_cuda.dll"
        # Tauri may rename the host executable to productName at bundle time.
        host = build / "openexplicit-desktop.exe"
        if not host.exists():
            host = build / "OpenExplicit Desktop.exe"
        shutil.copy2(plugin, output / plugin.name)
        with zipfile.ZipFile(output / f"{base}-portable.zip", "w", zipfile.ZIP_DEFLATED) as archive:
            for path in [*files, host, resources / "openexplicit.exe", plugin]:
                archive.write(path, path.name)
            archive.write("desktop/README.md", "Desktop.md")
    else:
        files.append(resources / "openexplicit")
        if platform == "linux-x64":
            plugin = resources / "libopenexplicit_cuda.so"
            shutil.copy2(plugin, output / plugin.name)
            files.append(plugin)
        with tarfile.open(output / f"{base}-cli.tar.gz", "w:gz") as archive:
            for path in files:
                archive.add(path, arcname=f"{base}/{path.name}")


if __name__ == "__main__":
    package(os.environ["PLATFORM"], os.environ["RELEASE_TAG"])

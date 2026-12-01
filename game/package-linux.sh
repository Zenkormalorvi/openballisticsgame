#!/bin/sh
# Build on x86-64 Linux with the official LÖVE 11.5 AppImage and appimagetool.
set -eu
if [ "$#" -ne 1 ]; then
    echo "Usage: $0 /path/to/love-11.5-x86_64.AppImage" >&2
    exit 2
fi
root=$(dirname "$(realpath "$0")")
runtime=$(realpath "$1")
python3 "$root/package.py"
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT
cd "$stage"
"$runtime" --appimage-extract >/dev/null
app=squashfs-root
cp "$root/dist/Beacon-Ridge.love" "$app/"
mv "$app/AppRun" "$app/start-love"
cat > "$app/AppRun" <<'LAUNCH'
#!/bin/sh
set -eu
app_dir=$(dirname "$(readlink -f "$0")")
export FUSE_PATH="$app_dir/Beacon-Ridge.love"
exec "$app_dir/start-love" "$@"
LAUNCH
chmod +x "$app/AppRun"
rm -f "$app/.DirIcon"
cp "$root/linux/beacon-ridge.png" "$app/"
mv "$app/love.desktop" "$app/beacon-ridge.desktop"
cat > "$app/beacon-ridge.desktop" <<'DESKTOP'
[Desktop Entry]
Name=Beacon Ridge
Comment=Mountain range simulator
Exec=AppRun
Type=Application
Categories=Game;Simulation;
Terminal=false
Icon=beacon-ridge
DESKTOP
chmod -R a+rX "$app"
ARCH=x86_64 appimagetool "$app" "$stage/Beacon-Ridge-x86_64.AppImage"
install -m 755 "$stage/Beacon-Ridge-x86_64.AppImage" "$root/dist/"

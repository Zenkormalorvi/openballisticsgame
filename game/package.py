"""Produce the desktop LÖVE bundle and the muOS port."""
from io import BytesIO
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parent
DIST = ROOT / "dist"


def add(archive, name, data, mode=0o644):
    entry = ZipInfo(name, date_time=(2026, 1, 1, 0, 0, 0))
    entry.create_system = 3
    entry.external_attr = (0o100000 | mode) << 16
    archive.writestr(entry, data, compress_type=ZIP_DEFLATED)


def main():
    DIST.mkdir(exist_ok=True)
    bundle = BytesIO()
    with ZipFile(bundle, "w") as game:
        for source in sorted((ROOT / "src").glob("*.lua")):
            add(game, source.name, source.read_bytes())
        add(game, "LICENSE", (ROOT.parent / "LICENSE").read_bytes())
    (DIST / "Beacon-Ridge.love").write_bytes(bundle.getvalue())
    with ZipFile(DIST / "Beacon-Ridge-muOS.zip", "w") as port:
        for item in sorted((ROOT / "portmaster").rglob("*")):
            if item.is_file():
                name = item.relative_to(ROOT / "portmaster").as_posix()
                add(port, name, item.read_bytes(), 0o755 if item.suffix == ".sh" else 0o644)
        add(port, "beaconridge/beaconridge.love", bundle.getvalue())


if __name__ == "__main__":
    main()

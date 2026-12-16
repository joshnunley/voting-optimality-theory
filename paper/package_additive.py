"""Package the standalone manuscript with its exact checks, without build files."""

from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parents[1]
FILES = {
    "main.tex": "paper/additive.tex",
    "anc/examples/four_ranks.py": "examples/four_ranks.py",
    "anc/README.txt": "notes/additive-checks.txt",
    "anc/checks/additive.py": "checks/additive.py",
    "anc/checks/additive_counts.cpp": "checks/additive_counts.cpp",
    "anc/results/additive.csv": "results/additive.csv",
}


def package():
    target = ROOT / "output/arxiv/additive.zip"
    target.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(target, "w") as archive:
        for name, path in FILES.items():
            # Fixed timestamps and permissions keep repeated builds comparable.
            entry = ZipInfo(name)
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            archive.writestr(
                entry, (ROOT / path).read_bytes(), compress_type=ZIP_DEFLATED
            )
    print(target)


if __name__ == "__main__":
    package()

"""Execute the book notebooks in clean kernels, away from published figures."""
import os
from pathlib import Path
import shutil
import sys
import tempfile

import nbformat
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]


def check(path):
    print(f"Checking {path.relative_to(ROOT)}", flush=True)
    book = nbformat.read(path, as_version=4)
    nbformat.validate(book)
    skipped = 0
    for i, cell in enumerate(book.cells):
        if "skip-execution" in cell.metadata.get("tags", []):
            raise ValueError(f"Unexpected skip tag: {path}:{i}")
        if "external-data" in cell.metadata.get("tags", []):
            if path.name.startswith("chap"):
                raise ValueError(f"All chapter cells must run offline: {path}:{i}")
            compile(cell.source, f"{path.name}:{i}", "exec")
            print(f"  Syntax only, cell {i} requires {cell.metadata.requires}", flush=True)
            skipped += 1
            cell.metadata.tags.append("skip-execution")
    if not any(c.cell_type == 'code' for c in book.cells):
        print(f"Validated {path.name} (no code cells)")
        return
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / 'Figure').mkdir()
        (work / 'Data').mkdir()
        # Leave local headphone captures outside the offline test fixtures.
        for source in (ROOT / 'Data').iterdir():
            if source.is_file() and source.stem not in {"hd800", "hd800s", "orpheus"}:
                shutil.copyfile(source, work / 'Data' / source.name)
        shutil.copytree(ROOT / 'utils', work / 'utils', ignore=shutil.ignore_patterns('__pycache__'))
        client = NotebookClient(book, kernel_name='python3', timeout=300, allow_errors=False,
                                resources={'metadata': {'path': tmp}})
        client.execute()
    print(f"Passed {path.name} ({skipped} syntax-only cells)", flush=True)


if __name__ == '__main__':
    os.environ.update(MPLBACKEND='Agg', SPECTRAL_QUICK='1', SSQ_PARALLEL='0',
                      OMP_NUM_THREADS='2', NUMBA_NUM_THREADS='2', OPENBLAS_NUM_THREADS='1')
    paths = ([ROOT / arg for arg in sys.argv[1:]] if sys.argv[1:] else
             sorted(ROOT.glob('*.ipynb')) + sorted((ROOT / 'archive').glob('*.ipynb')))
    for path in paths:
        check(path)

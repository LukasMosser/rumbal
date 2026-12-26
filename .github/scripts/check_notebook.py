"""Execute the walkthrough from its own directory and check every saved result."""
import argparse
from difflib import unified_diff
from pathlib import Path

import nbformat
from nbclient import NotebookClient


def stdout(cell):
    for output in cell.outputs:
        if output.output_type != "stream" or output.name != "stdout":
            raise ValueError(f"Unexpected output in {cell.id}: {output}")
    return "".join(output.text for output in cell.outputs)


def check(path):
    notebook = nbformat.read(path, as_version=nbformat.NO_CONVERT)
    nbformat.validate(notebook)
    cells = [cell for cell in notebook.cells if cell.cell_type == "code"]
    if len(cells) != 18:
        raise ValueError(f"Expected setup and 17 examples, found {len(cells)} code cells")

    expected = [stdout(cell) for cell in cells]
    for cell in cells:
        cell.outputs = []
        cell.execution_count = None
    NotebookClient(notebook, timeout=120, force_raise_errors=True).execute(
        cwd=str(path.resolve().parent)
    )

    for number, (cell, saved) in enumerate(zip(cells, expected, strict=True), 1):
        if cell.execution_count != number:
            raise ValueError(f"Cell {cell.id} did not execute in order")
        result = stdout(cell)
        if result != saved:
            diff = unified_diff(saved.splitlines(True), result.splitlines(True), "saved", "actual")
            raise ValueError(f"Output changed in {cell.id}\n{''.join(diff)}")
    print(f"Verified all {len(cells)} code cells in {path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("notebook", type=Path, nargs="?", default=Path("examples/usage/Rumbal.ipynb"))
    check(parser.parse_args().notebook)

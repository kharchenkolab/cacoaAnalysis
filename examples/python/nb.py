"""Building blocks of the example notebook generators: markdown and code cells, written as a notebook next to the generator."""
from pathlib import Path

import nbformat
from nbformat.v4 import new_code_cell, new_markdown_cell, new_notebook


class Notebook:
    def __init__(self):
        self.cells = []

    def md(self, s: str):
        self.cells.append(new_markdown_cell(s.strip("\n")))

    def code(self, s: str):
        self.cells.append(new_code_cell(s.strip("\n")))

    def write(self, path):
        nb = new_notebook(cells=self.cells, metadata={"kernelspec": {"name": "python3", "display_name": "Python 3", "language": "python"},
                                                      "language_info": {"name": "python"}})
        path = Path(path); nbformat.write(nb, path); print("wrote", path)

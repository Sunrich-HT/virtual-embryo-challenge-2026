"""One module per board. Each defines BOARD, a `pipeline.Board` with its config and its four step functions."""
import importlib

BOARDS = ("t1", "heart", "embryo", "t3")


def load(name: str):
    return importlib.import_module(f"{__name__}.{name}").BOARD

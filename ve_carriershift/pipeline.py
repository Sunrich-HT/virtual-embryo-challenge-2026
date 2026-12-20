"""The four steps shared by every board, and the object that carries state from one step to the next."""
from __future__ import annotations
import hashlib, json, os, time
from dataclasses import dataclass, field
from typing import Any, Callable

STEPS = ("carrier", "composition", "shift", "head")


@dataclass
class Context:
    board: str
    data_root: str          # directory holding the released data and the public references (see docs/DATA.md)
    params_dir: str         # the repository's params/ directory
    cfg: dict
    pool: dict = field(default_factory=dict)    # carrier: the real cells available to this board
    rows: dict = field(default_factory=dict)    # composition: the rows drawn from the pool
    X: Any = None                               # shift: expression of the drawn rows after the shift
    out: dict = field(default_factory=dict)     # head: X, obs_names, var_names and, if the board has them, coords, celltype
    log: list = field(default_factory=list)

    def data(self, rel: str) -> str:
        return os.path.join(self.data_root, rel)

    def param(self, rel: str) -> str:
        return os.path.join(self.params_dir, rel)


@dataclass(frozen=True)
class Board:
    name: str               # t1 | heart | embryo | t3
    title: str
    submission: str         # submission name on the challenge site
    file_name: str          # name of the submitted file
    sha256: str             # SHA-256 of the submitted file
    threads: int            # BLAS threads (0 = unrestricted); fixed before numpy is imported
    config: dict
    carrier: Callable[[Context], dict]
    composition: Callable[[Context], dict]
    shift: Callable[[Context], dict]
    head: Callable[[Context], dict]
    output: dict = field(default_factory=dict)   # options of ops.write_board: sparse, gzip, uns


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(8 << 20), b""):
            h.update(b)
    return h.hexdigest()


def run(board: Board, data_root: str, params_dir: str, out_dir: str) -> tuple[str, Context]:
    """Run the four steps in order, write the board file, return its path and the context."""
    os.makedirs(out_dir, exist_ok=True)
    ctx = Context(board=board.name, data_root=data_root, params_dir=params_dir, cfg=dict(board.config))
    for step in STEPS:
        t0 = time.time()
        facts = getattr(board, step)(ctx) or {}
        ctx.log.append(dict(step=step, seconds=round(time.time() - t0, 1), **facts))
        print(f"[{board.name}] {step:<11} {json.dumps(facts, default=str)}", flush=True)
    from .ops import write_board
    path = os.path.join(out_dir, board.file_name)
    write_board(path, **ctx.out, **board.output)
    return path, ctx

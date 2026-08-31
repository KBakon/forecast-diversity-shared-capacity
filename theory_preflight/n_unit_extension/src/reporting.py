from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from pathlib import Path


def fraction_string(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}" if value.denominator != 1 else str(value.numerator)


def decimal_string(value: Fraction, digits: int = 12) -> str:
    return f"{float(value):.{digits}f}"


def sha256_manifest(root: Path) -> str:
    lines: list[str] = []
    for path in sorted(p for p in root.rglob("*") if p.is_file()):
        digest = sha256(path.read_bytes()).hexdigest()
        rel = path.relative_to(root).as_posix()
        lines.append(f"{digest}  {rel}")
    return "\n".join(lines) + "\n"

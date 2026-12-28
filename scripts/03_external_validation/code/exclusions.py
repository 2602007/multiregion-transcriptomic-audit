"""Private, two-key exclusion file for the predefined MADRC sensitivity check."""
import os
import re
from pathlib import Path

def load_exclusions(eligible=None):
    raw = os.environ.get("MADRC_EXCLUSIONS")
    if not raw:
        raise ValueError("Set MADRC_EXCLUSIONS to a private two-line file")
    path = Path(raw)
    if not path.is_absolute() or not path.is_file():
        raise ValueError("An absolute path to a readable exclusion file is required")
    values = path.read_text(encoding="utf-8").splitlines()
    if len(values) != 2 or len(set(values)) != 2 or any(
        not re.fullmatch("[1-9][0-9]{0,8}", x) for x in values
    ):
        raise ValueError("Expected two distinct positive integer keys, one per line")
    keys = [int(x) for x in values]
    if eligible is not None and not set(keys).issubset(set(eligible)):
        raise ValueError("Exclusion keys must belong to the eligible set")
    return keys

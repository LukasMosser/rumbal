"""Reproduce the 20-step Volve Flow deck from the pinned full history."""
import argparse
from hashlib import sha256
from pathlib import Path

FULL = "87969e82dd315d769b1ac70cd0b83abc83c7f06de1bd42c0fa7be3282dcc94a7"
MATCHED = "625b3c44a3580ea987fc2b312cfa401bb52673b080b7901a2be8fb73c0430101"


def truncate(deck):
    """Retain controls before the final endpoint, omitting those that follow."""
    if sha256(deck).hexdigest() != FULL:
        raise ValueError("Expected the original 339-interval Volve Flow deck")
    prefix, schedule = deck.split(b"\nSCHEDULE\n")
    for month, steps in ((b"11 'JAN'", b"1 3 3.5 3.5"),
                         (b"11 'MAR'", b"5 2.5 2.5"),
                         (b"10 'MAY'", b"4 6")):
        before, after = schedule.split(b"\nDATES\n" + month + b" 2008 /\n/\n")
        schedule = before + b"\nTSTEP\n" + steps + b" /\n" + (b"END\n" if month == b"10 'MAY'" else after)
    result = prefix + b"\nSCHEDULE\n" + schedule
    if sha256(result).hexdigest() != MATCHED:
        raise ValueError("Unexpected matched Volve deck digest")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("deck", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = truncate(args.deck.read_bytes())
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("xb") as f:
        f.write(data)
    print(MATCHED, args.output)

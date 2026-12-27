"""Turn values into short, readable markdown."""


def num(value, digits: int = 3, unit: str = "") -> str:
    """Format a number with its unit, or 'n/a' if it is missing."""
    if value is None:
        return "n/a"
    if isinstance(value, bool):
        return yes_no(value)
    text = f"{value:.{digits}f}"
    if float(text) == 0:
        text = text.lstrip("-")  # avoid "-0.000"
    return f"{text} {unit}".rstrip()


def yes_no(value) -> str:
    return "n/a" if value is None else "yes" if value else "no"


def table(headers: list[str], rows: list[list]) -> str:
    lines = ["| " + " | ".join(headers) + " |", "|" + "---|" * len(headers)]
    lines += ["| " + " | ".join("n/a" if cell is None else str(cell) for cell in row) + " |" for row in rows]
    return "\n".join(lines)


def properties(pairs: list[tuple[str, object]]) -> str:
    """A two-column table, leaving out properties that are missing."""
    return table(["Property", "Value"], [[k, v] for k, v in pairs if v not in (None, "n/a", "")])


def matrix(rows, digits: int = 2) -> str:
    """A small tensor as an aligned code block."""
    cells = [[num(value, digits) for value in row] for row in rows]
    width = max(len(cell) for row in cells for cell in row)
    return "```\n" + "\n".join("  ".join(cell.rjust(width) for cell in row) for row in cells) + "\n```"


def hkl(indices) -> str:
    return "(" + " ".join(str(i) for i in indices) + ")"


def notes(*items: str) -> str:
    """Limits the reader should know about."""
    return "\n".join(f"> Note: {item}" for item in items)


def join(*parts: str) -> str:
    return "\n\n".join(part for part in parts if part)

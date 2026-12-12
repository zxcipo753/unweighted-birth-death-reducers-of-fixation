import ast
from pathlib import Path

source = Path("verify_unweighted_bd_reducers.py").read_text(encoding="ascii")
tree = ast.parse(source)
nodes = list(ast.walk(tree))


def allowed_import(node):
    return (
        isinstance(node, ast.ImportFrom)
        and node.module == "fractions"
        and node.level == 0
        and [a.name for a in node.names] == ["Fraction"]
    )


counts = (
    sum(isinstance(x, ast.Assert) for x in nodes),
    sum(
        isinstance(x, ast.Constant) and isinstance(x.value, (float, complex))
        for x in nodes
    ),
    sum(isinstance(x, ast.Div) for x in nodes),
    sum(
        (isinstance(x, (ast.Import, ast.ImportFrom)) and not allowed_import(x))
        or (
            isinstance(x, ast.Name)
            and x.id
            in (
                "exec",
                "eval",
                "__import__",
                "compile",
                "open",
                "globals",
                "locals",
                "getattr",
                "setattr",
            )
        )
        for x in nodes
    ),
)
print("/".join(map(str, counts)))
if any(counts):
    raise SystemExit(1)

"""The part of the R language that model formulas use: parser and deparser.

Everything is a call, as in R: ``x + y`` is ``Call('+', [x, y])`` and a parenthesised expression is ``Call('(', [e])``.
``deparse`` follows R's rules, so term labels and column names (``I(age/10)``, ``splines::ns(age, 3)1``) are R's.
"""
import re

from ._errors import InvalidInputError
from ._format import as_character_num


class FormulaError(InvalidInputError):
    """A formula that cannot be parsed, or a term that cannot be used."""


class Node:
    __slots__ = ("pos", "_key")

    def key(self):
        if self._key is None:
            self._key = self._make_key()
        return self._key

    def __eq__(self, other):
        return isinstance(other, Node) and self.key() == other.key()

    def __hash__(self):
        return hash(self.key())

    def __repr__(self):
        return f"<{type(self).__name__} {deparse(self)}>"


class Sym(Node):
    __slots__ = ("name",)

    def __init__(self, name, pos=0):
        self.name, self.pos, self._key = name, pos, None

    def _make_key(self):
        return ("sym", self.name)


class Num(Node):
    __slots__ = ("value", "integer")

    def __init__(self, value, integer=False, pos=0):
        self.value, self.integer, self.pos, self._key = float(value), integer, pos, None

    def _make_key(self):
        return ("num", self.value, self.integer)


class Str(Node):
    __slots__ = ("value",)

    def __init__(self, value, pos=0):
        self.value, self.pos, self._key = value, pos, None

    def _make_key(self):
        return ("str", self.value)


class Lit(Node):
    """TRUE, FALSE, NA, NULL, Inf, NaN."""
    __slots__ = ("name",)

    def __init__(self, name, pos=0):
        self.name, self.pos, self._key = name, pos, None

    def _make_key(self):
        return ("lit", self.name)


class Call(Node):
    __slots__ = ("fn", "args", "names")

    def __init__(self, fn, args, names=None, pos=0):
        self.fn = Sym(fn) if isinstance(fn, str) else fn
        self.args = tuple(args)
        self.names = tuple(names) if names is not None else (None,) * len(self.args)
        self.pos, self._key = pos, None

    def _make_key(self):
        return ("call", self.fn.key(), tuple(a.key() for a in self.args), self.names)


def call_name(node):
    """The name of the function of a call to a plain name (``log`` in ``log(x)``); None otherwise."""
    return node.fn.name if isinstance(node, Call) and isinstance(node.fn, Sym) else None


def qualified_name(node):
    """``log`` for ``log(x)`` and ``splines::ns`` for ``splines::ns(x)``; None for anything else."""
    if not isinstance(node, Call):
        return None
    f = node.fn
    if isinstance(f, Sym):
        return f.name
    if isinstance(f, Call) and call_name(f) in ("::", ":::") and all(isinstance(a, Sym) for a in f.args):
        return f"{f.args[0].name}{call_name(f)}{f.args[1].name}"
    return None


def symbols(node):
    """Every name in an expression, function names included (what R's terms() removes from `.`)."""
    out = []
    if isinstance(node, Sym):
        out.append(node.name)
    elif isinstance(node, Call):
        out += symbols(node.fn)
        for a in node.args:
            out += symbols(a)
    return out


# ---------------------------------------------------------------------------------------------- tokenizer
_TOKEN = re.compile(r"""
    (?P<ws>\s+)
  | (?P<num>(?:0[xX][0-9a-fA-F]+|(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)L?)
  | (?P<name>(?:[^\W\d_]|\.(?!\d))[\w.]*)
  | (?P<bt>`(?:[^`\\]|\\.)*`)
  | (?P<str>"(?:[^"\\]|\\.)*"|'(?:[^'\\]|\\.)*')
  | (?P<op>%[^%\n]*%|:::|::|\|\||&&|<=|>=|==|!=|<-|\*\*|\|>|[-+*/^:~|&!<>=(),?\[\]{}$@])
""", re.X)

_LITERALS = {"TRUE", "FALSE", "NA", "NULL", "Inf", "NaN"}
_RESERVED = {"if", "else", "repeat", "while", "function", "for", "next", "break", "in",
             "NA_integer_", "NA_real_", "NA_character_", "NA_complex_"} | _LITERALS
_ESC = {"n": "\n", "t": "\t", "r": "\r", "\\": "\\", '"': '"', "'": "'", "0": "\0", "a": "\a", "b": "\b", "f": "\f",
        "v": "\v", "`": "`"}


def _unescape(body, text, pos):
    out, i = [], 0
    while i < len(body):
        c = body[i]
        if c == "\\" and i + 1 < len(body):
            e = body[i + 1]
            if e not in _ESC:
                raise FormulaError(f"unsupported escape '\\{e}' at position {pos + i + 1} in {text!r}")
            out.append(_ESC[e])
            i += 2
        else:
            out.append(c)
            i += 1
    return "".join(out)


def _tokens(text):
    out, i = [], 0
    while i < len(text):
        m = _TOKEN.match(text, i)
        if not m:
            raise FormulaError(f"unexpected character {text[i]!r} at position {i + 1} in {text!r}")
        kind = m.lastgroup
        if kind != "ws":
            out.append((kind, m.group(), i))
        i = m.end()
    out.append(("eof", "", len(text)))
    return out


# ---------------------------------------------------------------------------------------------- parser
# binding power of the binary operators (R's ?Syntax, from low to high); '^' is right-associative
_BINARY = {"~": 2, "||": 3, "|": 3, "&&": 4, "&": 4,
           "<": 6, ">": 6, "<=": 6, ">=": 6, "==": 6, "!=": 6,
           "+": 7, "-": 7, "*": 8, "/": 8, ":": 10, "^": 12}
_COMPARISON = {"<", ">", "<=", ">=", "==", "!="}
_UNARY_PREC = 11


class _Parser:
    def __init__(self, text):
        self.text, self.toks, self.i, self.depth = text, _tokens(text), 0, 0

    def peek(self):
        return self.toks[self.i]

    def take(self):
        t = self.toks[self.i]
        self.i += 1
        return t

    def fail(self, tok, what="unexpected"):
        kind, val, pos = tok
        shown = "end of the formula" if kind == "eof" else repr(val)
        raise FormulaError(f"{what} {shown} at position {pos + 1} in {self.text!r}")

    def expect(self, op):
        t = self.take()
        if t[0] != "op" or t[1] != op:
            self.fail(t)

    def binary_prec(self, tok):
        kind, val, _ = tok
        if kind != "op":
            return None
        if val == "**":
            return 12
        if val == "|>":
            return 9
        if val.startswith("%") and val.endswith("%") and len(val) >= 2:
            return 9
        return _BINARY.get(val)

    def parse_expr(self, min_prec=0):
        left = self.parse_prefix()
        prev_cmp = False
        while True:
            tok = self.peek()
            prec = self.binary_prec(tok)
            if prec is None or prec < min_prec:
                return left
            op = tok[1]
            if op == "**":
                op = "^"
            if op == "|>":
                self.fail(tok, "unsupported operator")
            if op == "~" and self.depth > 0:
                raise FormulaError(f"a formula inside an expression (position {tok[2] + 1}) is not supported in {self.text!r}")
            if op in _COMPARISON:
                if prev_cmp:
                    self.fail(tok, "unexpected comparison")
                prev_cmp = True
            self.take()
            right = self.parse_expr(prec if op == "^" else prec + 1)
            left = Call(op, [left, right], pos=tok[2])

    def parse_prefix(self):
        tok = self.peek()
        kind, val, pos = tok
        if kind == "op" and val in ("-", "+"):
            self.take()
            return Call(val, [self.parse_expr(_UNARY_PREC)], pos=pos)
        if kind == "op" and val == "!":
            self.take()
            return Call("!", [self.parse_expr(5)], pos=pos)
        if kind == "op" and val == "~":
            self.take()
            if self.depth > 0:
                raise FormulaError(f"a formula inside an expression (position {pos + 1}) is not supported in {self.text!r}")
            return Call("~", [self.parse_expr(3)], pos=pos)
        return self.parse_postfix()

    def parse_postfix(self):
        node = self.parse_primary()
        while self.peek()[:2] == ("op", "("):
            if not (isinstance(node, Sym) or qualified_name(Call(node, [])) is not None):
                self.fail(self.peek())
            pos = self.take()[2]
            args, names = self.parse_args()
            node = Call(node, args, names, pos=node.pos if node.pos is not None else pos)
        return node

    def parse_args(self):
        args, names = [], []
        self.depth += 1
        if self.peek()[:2] == ("op", ")"):
            self.take()
            self.depth -= 1
            return args, names
        while True:
            name = None
            kind, val, _ = self.peek()
            nxt = self.toks[self.i + 1]
            if kind in ("name", "bt", "str") and nxt[:2] == ("op", "="):
                name = val[1:-1] if kind in ("bt", "str") else val
                self.take()
                self.take()
            args.append(self.parse_expr(3))
            names.append(name)
            t = self.take()
            if t[:2] == ("op", ")"):
                break
            if t[:2] != ("op", ","):
                self.fail(t)
        self.depth -= 1
        return args, names

    def parse_primary(self):
        tok = self.take()
        kind, val, pos = tok
        if kind == "num":
            integer = val.endswith("L")
            body = val[:-1] if integer else val
            return Num(int(body, 16) if body[:2].lower() == "0x" else float(body), integer, pos)
        if kind == "str":
            return Str(_unescape(val[1:-1], self.text, pos), pos)
        if kind == "bt":
            return Sym(_unescape(val[1:-1], self.text, pos), pos)
        if kind == "name":
            if val in _LITERALS:
                return Lit(val, pos)
            if val in _RESERVED:
                raise FormulaError(f"unsupported syntax {val!r} at position {pos + 1} in {self.text!r}")
            node = Sym(val, pos)
            t = self.peek()
            if t[0] == "op" and t[1] in ("::", ":::"):
                self.take()
                t2 = self.take()
                if t2[0] not in ("name", "bt"):
                    self.fail(t2)
                node = Call(t[1], [node, Sym(t2[1] if t2[0] == "name" else t2[1][1:-1], t2[2])], pos=pos)
            return node
        if kind == "op" and val == "(":
            self.depth += 1
            e = self.parse_expr(0)
            self.expect(")")
            self.depth -= 1
            return Call("(", [e], pos=pos)
        if kind == "op" and val in ("[", "{", "$", "@", "?", "<-", "="):
            self.fail(tok, "unsupported syntax")
        self.fail(tok)


def parse_expression(text):
    """One R expression (no formula operator ~ at the top level)."""
    p = _Parser(text)
    node = p.parse_expr(0)
    if p.peek()[0] != "eof":
        p.fail(p.peek())
    return node


def parse_formula(text):
    """A formula string as ``Call('~', [lhs, rhs])`` or ``Call('~', [rhs])``."""
    if not isinstance(text, str):
        raise FormulaError(f"the formula must be a string such as 'Event(time, status) ~ x + strata(g)', not {type(text).__name__}")
    p = _Parser(text)
    node = p.parse_expr(0)
    if p.peek()[0] != "eof":
        p.fail(p.peek())
    if call_name(node) != "~":
        raise FormulaError(f"{text!r} is not a formula: it has no '~'")
    if any(call_name(a) == "~" for a in node.args):
        raise FormulaError(f"more than one '~' in {text!r}")
    return node


# ---------------------------------------------------------------------------------------------- deparse
_TIGHT = {"/", "^", ":", "%%", "%/%"}
_SPACED = {"+", "-", "*", "==", "!=", "<", ">", "<=", ">=", "&", "&&", "|", "||", "~"}


def is_syntactic(name):
    if not name or name in _RESERVED:
        return False
    if name == ".":
        return True
    c = name[0]
    if not (c.isalpha() or (c == "." and not (len(name) > 1 and name[1].isdigit()))):
        return False
    return all(ch.isalnum() or ch in "._" for ch in name)


def _deparse_name(name):
    return name if is_syntactic(name) else "`" + name.replace("\\", "\\\\").replace("`", "\\`") + "`"


def _deparse_string(s):
    out = ['"']
    for ch in s:
        if ch == '"':
            out.append('\\"')
        elif ch == "\\":
            out.append("\\\\")
        elif ch == "\n":
            out.append("\\n")
        elif ch == "\t":
            out.append("\\t")
        elif ch == "\r":
            out.append("\\r")
        elif ord(ch) < 32:
            out.append(f"\\{ord(ch):03o}")
        else:
            out.append(ch)
    out.append('"')
    return "".join(out)


def deparse(node):
    """The text R's deparse() gives for the expression."""
    if isinstance(node, Sym):
        return _deparse_name(node.name)
    if isinstance(node, Num):
        return f"{int(node.value)}L" if node.integer else as_character_num(node.value)
    if isinstance(node, Str):
        return _deparse_string(node.value)
    if isinstance(node, Lit):
        return node.name
    name, args = call_name(node), node.args
    if name == "(" and len(args) == 1:
        return "(" + deparse(args[0]) + ")"
    if name in ("::", ":::") and len(args) == 2:
        return deparse(args[0]) + name + deparse(args[1])
    if name in ("-", "+", "!", "~") and len(args) == 1:
        return name + deparse(args[0])
    if name is not None and len(args) == 2 and all(n is None for n in node.names):
        if name in _TIGHT:
            return deparse(args[0]) + name + deparse(args[1])
        if name in _SPACED or (name.startswith("%") and name.endswith("%") and len(name) >= 2):
            return f"{deparse(args[0])} {name} {deparse(args[1])}"
    fn = deparse(node.fn)
    parts = [deparse(a) if n is None else f"{_deparse_name(n)} = {deparse(a)}" for a, n in zip(args, node.names)]
    return f"{fn}({', '.join(parts)})"

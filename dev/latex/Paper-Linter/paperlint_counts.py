import os
import re
from pathlib import Path

import latex_parse as lp
import tex_structure as ts


WORD_RE = re.compile(r"[A-Za-z]+(?:'[A-Za-z]+)?")
FLOAT_ENVS = {"figure", "table", "listing"}
MATH_ENVS = {"align", "equation", "eqnarray", "gather", "multline", "split"}


def _root_text():
    if not ts.is_document_root or not ts.current_file_path:
        return None
    root = os.path.abspath(ts.current_file_path)
    return ts.expand_includes(root, root_dir=os.path.dirname(root))


def _document_content(text):
    documents = lp.environment_nodes(text, "document")
    if documents:
        text = lp.environment_contents(documents[0], text)

    cut_points = [
        node.pos for node in lp.iter_nodes(text)
        if (
            isinstance(node, lp.LatexMacroNode)
            and node.macroname in {"appendix", "bibliography", "printbibliography"}
        ) or (
            isinstance(node, lp.LatexEnvironmentNode)
            and node.environmentname.rstrip("*") in {"appendix", "appendices", "thebibliography"}
        )
    ]
    return text[:min(cut_points)] if cut_points else text


def _word_count(text):
    plain = lp.plain_text(text, skip_environments=FLOAT_ENVS | MATH_ENVS)
    return len(WORD_RE.findall(plain))


def check_abstract_word_count():
    text = _root_text()
    if text is None:
        return []
    abstracts = lp.environment_nodes(text, "abstract")
    if not abstracts:
        return [(-1, "Missing abstract for abstract word count check")]
    count = _word_count(" ".join(lp.environment_contents(node, text) for node in abstracts))
    if count > 250:
        return [(-1, "Abstract has %d words (limit: 250)" % count)]
    return []


def check_total_word_count():
    text = _root_text()
    if text is None:
        return []
    count = _word_count(_document_content(text))
    if count < 4000 or count > 6000:
        return [(-1, "Document has %d words (required range: 4000-6000, excluding captions/references/appendix)" % count)]
    return []


def check_highlights_limits():
    text = _root_text()
    if text is None:
        return []
    highlights = lp.environment_nodes(text, "highlights")
    if not highlights:
        return [(-1, "Missing highlights section")]

    items = []
    for block in highlights:
        nodes = [
            node for node in block.nodelist or []
            if isinstance(node, lp.LatexMacroNode) and node.macroname == "item"
        ]
        block_end = max((node.pos + node.len for node in block.nodelist or []), default=block.pos + block.len)
        for index, item in enumerate(nodes):
            end = nodes[index + 1].pos if index + 1 < len(nodes) else block_end
            item_text = lp.plain_text(text[item.pos + item.len:end])
            if item_text.strip():
                items.append(item_text.strip())

    warnings = []
    if len(items) < 3 or len(items) > 5:
        warnings.append((-1, "Highlights contain %d bullets (required range: 3-5)" % len(items)))
    for index, item in enumerate(items, start=1):
        if len(item) > 85:
            warnings.append((-1, "Highlight bullet %d has %d characters (limit: 85 including spaces)" % (index, len(item))))
    return warnings

def check_citation_count():
    text = _root_text()
    if text is None:
        return []
    citations = set()
    for node in lp.macro_nodes(text):
        if not node.macroname.lower().startswith("cite"):
            continue
        arguments = lp.argument_groups(node)
        if not arguments:
            continue
        for key in lp.group_contents(arguments[-1], text).split(","):
            if key.strip():
                citations.add(key.strip())
    if len(citations) > 50:
        return [(-1, "Document cites %d unique references (limit: 50)" % len(citations))]
    return []


def check_keyword_count():
    text = _root_text()
    if text is None:
        return []
    blocks = lp.environment_nodes(text, "keyword")
    if not blocks:
        return [(-1, "Missing keyword section")]

    keywords = []
    for block in blocks:
        parts = []
        cursor = min((node.pos for node in block.nodelist or []), default=block.pos + block.len)
        block_end = max((node.pos + node.len for node in block.nodelist or []), default=cursor)
        for node in block.nodelist or []:
            if isinstance(node, lp.LatexMacroNode) and node.macroname == "sep":
                parts.append(text[cursor:node.pos])
                cursor = node.pos + node.len
        parts.append(text[cursor:block_end])
        keywords.extend(part for part in (lp.plain_text(item).strip() for item in parts) if part)

    if len(keywords) < 1 or len(keywords) > 6:
        return [(-1, "Keyword section has %d keywords (required range: 1-6)" % len(keywords))]
    return []


def _png_dimensions(path):
    with open(path, "rb") as handle:
        header = handle.read(24)
    if header[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    return int.from_bytes(header[16:20], "big"), int.from_bytes(header[20:24], "big")


def _jpeg_dimensions(path):
    with open(path, "rb") as handle:
        data = handle.read()
    if not data.startswith(b"\xff\xd8"):
        return None
    index = 2
    while index < len(data) - 1:
        if data[index] != 0xff:
            index += 1
            continue
        marker = data[index + 1]
        index += 2
        if marker in {0xd8, 0xd9}:
            continue
        if index + 1 >= len(data):
            return None
        segment_length = int.from_bytes(data[index:index + 2], "big")
        if segment_length < 2 or index + segment_length > len(data):
            return None
        if marker in {0xc0, 0xc1, 0xc2, 0xc3, 0xc5, 0xc6, 0xc7, 0xc9, 0xca, 0xcb, 0xcd, 0xce, 0xcf}:
            height = int.from_bytes(data[index + 3:index + 5], "big")
            width = int.from_bytes(data[index + 5:index + 7], "big")
            return width, height
        index += segment_length
    return None


def _pdf_dimensions(path):
    with open(path, "rb") as handle:
        content = handle.read().decode("latin1", errors="ignore")
    match = re.search(
        r"/MediaBox\s*\[\s*(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)\s*\]",
        content,
    )
    if not match:
        return None
    x0, y0, x1, y1 = map(float, match.groups())
    width, height = abs(x1 - x0), abs(y1 - y0)
    return (width, height) if width and height else None


def _image_dimensions(path):
    try:
        extension = Path(path).suffix.lower()
        if extension == ".png":
            return _png_dimensions(path)
        if extension in {".jpg", ".jpeg"}:
            return _jpeg_dimensions(path)
        if extension == ".pdf":
            return _pdf_dimensions(path)
    except OSError:
        return None
    return None


def check_graphical_abstract_dimensions():
    text = _root_text()
    if text is None:
        return []
    blocks = lp.environment_nodes(text, "graphicalabstract")
    if not blocks:
        return [(-1, "Missing graphical abstract")]

    image_path = None
    for block in blocks:
        for node in lp.walk_nodes(block.nodelist):
            if not isinstance(node, lp.LatexMacroNode) or node.macroname != "includegraphics":
                continue
            arguments = lp.argument_groups(node)
            if arguments:
                root = os.path.abspath(ts.current_file_path)
                image_path = ts.resolve_included_file(root, lp.group_contents(arguments[-1], text), os.path.dirname(root))
                if image_path:
                    break
        if image_path:
            break
    if image_path is None:
        return [(-1, "Graphical abstract does not include a resolvable image file")]

    dimensions = _image_dimensions(image_path)
    if dimensions is None:
        return [(-1, "Could not determine graphical abstract dimensions for '%s'" % image_path)]

    width, height = dimensions
    expected_ratio = 1328 / 531
    if width <= height or abs(width / height - expected_ratio) > 0.01 or width < 1328 or height < 531:
        return [(-1, "Graphical abstract dimensions are %.1f x %.1f; expected landscape with ratio 1328:531 and minimum size 1328 x 531" % (width, height))]
    return []


def is_small_fraction_term(term):
    stripped = term.strip()
    if not stripped or any(operator in stripped for operator in ("+", "-", "*", "/", "=", r"\frac", r"\sum", r"\int", r"\prod", r"\sqrt")):
        return False
    return len(stripped) <= 8 and " " not in stripped


def check_small_fraction_solidus():
    warnings = []
    for line_number, line in enumerate(ts.tex_lines_clean):
        if ts.in_code(line_number):
            continue
        for node in lp.macro_nodes(line, "frac"):
            arguments = lp.argument_groups(node)
            if len(arguments) < 2:
                continue
            numerator, denominator = (lp.group_contents(group, line) for group in arguments[-2:])
            if is_small_fraction_term(numerator) and is_small_fraction_term(denominator):
                warnings.append((
                    line_number,
                    "Use solidus (/) instead of horizontal fraction line for small terms: %s/%s" % (
                        numerator.strip(), denominator.strip()
                    ),
                    (node.pos, node.pos + node.len),
                ))
    return warnings


def check_e_power_exp():
    warnings = []
    pattern = re.compile(r"(?<![A-Za-z\\])e\s*\^\s*(\{[^{}]+\}|\\[A-Za-z@]+|[A-Za-z0-9]+)")
    for line_number, line in enumerate(ts.tex_lines_clean):
        if ts.in_code(line_number):
            continue
        if ts.in_equation(line_number):
            segments = [(0, line)]
        else:
            segments = []
            for node in lp.math_nodes(line):
                content_start = node.pos + len(node.delimiters[0])
                segments.append((content_start, lp.math_contents(node, line)))
        for start, content in segments:
            warnings.extend(
                (line_number, "Denote powers of e with \\exp(...) instead of e^...", (start + match.start(), start + match.end()))
                for match in pattern.finditer(content)
            )
    return warnings

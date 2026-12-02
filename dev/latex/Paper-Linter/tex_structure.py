import os
import re
from bisect import bisect_right

import latex_parse as lp

tex = None
tex_lines = None
tex_lines_clean = None
tex_lines_math_masked = None
tex_lines_math_texttt_masked = None
in_env = None
envs = None
is_document_root = False
current_file_path = None

FLOAT_ENVS = ["figure", "listing", "table"]
SENTENCE_END_RE = re.compile(r"(?<!\\)[.!?](?=(?:['\")\]}]*)(?:\s|$))")
COMMON_SENTENCE_ABBREVIATIONS = ("lin", "nonlin", "ineq", "homog", "partic")


def file_has_document_environment(path):
    try:
        with open(path) as handle:
            content = handle.read()
    except OSError:
        return False
    return bool(lp.environment_nodes(content, "document"))


def strip_tex_comments(text):
    return lp.strip_comments(text)


def resolve_included_file(base_file, target, root_dir=None):
    target = target.strip().strip('"').strip("'")
    if not target:
        return None

    base_dir = os.path.dirname(base_file)
    candidates = []

    if os.path.isabs(target):
        candidates.append(target)
    else:
        candidates.append(os.path.join(base_dir, target))
        if root_dir is not None:
            candidates.append(os.path.join(root_dir, target))

    if not os.path.splitext(target)[1]:
        extensions = [".tex", ".tikz", ".ltx"]
        for candidate in list(candidates):
            for extension in extensions:
                candidates.append(candidate + extension)

    for candidate in candidates:
        if os.path.isfile(candidate):
            return os.path.normpath(candidate)
    return None


def expand_includes(file_path, root_dir=None, visited=None):
    if visited is None:
        visited = set()

    file_path = os.path.abspath(os.path.normpath(file_path))
    if file_path in visited:
        return ""
    visited.add(file_path)

    with open(file_path, encoding="utf-8") as handle:
        content = handle.read()

    replacements = []
    for node in lp.iter_nodes(content):
        if not isinstance(node, lp.LatexMacroNode) or node.macroname not in {"input", "include"}:
            continue
        arguments = lp.argument_groups(node)
        if not arguments:
            continue
        target = lp.group_contents(arguments[-1], content)
        included_file = resolve_included_file(file_path, target, root_dir=root_dir)
        replacement = expand_includes(included_file, root_dir, visited) if included_file else " "
        replacements.append((node.pos, node.pos + node.len, replacement))

    expanded = []
    cursor = 0
    for start, end, replacement in replacements:
        expanded.extend((content[cursor:start], replacement))
        cursor = end
    expanded.append(content[cursor:])
    return "".join(expanded)


def should_ignore_file(file_path, ignore_specs):
    normalized_path = os.path.normpath(file_path)
    file_name = os.path.basename(normalized_path)
    for spec in ignore_specs:
        normalized_spec = os.path.normpath(spec)
        if normalized_path == normalized_spec:
            return True
        if file_name == os.path.basename(normalized_spec):
            return True
        if normalized_path.endswith(normalized_spec):
            return True
        if normalized_path.endswith(spec):
            return True
    return False


def collect_tex_files(root_path, ignore_specs=None):
    if ignore_specs is None:
        ignore_specs = []

    root_dir = root_path if not root_path.endswith(".tex") else os.path.dirname(os.path.normpath(root_path))

    if root_path.endswith(".tex"):
        initial_files = [os.path.normpath(root_path)]
    else:
        all_tex_files = []
        root_tex_files = []
        for path, subdirs, files in os.walk(root_path):
            for f in files:
                if f.endswith(".tex"):
                    file_path = os.path.join(path, f)
                    file_path = os.path.normpath(file_path)
                    all_tex_files.append(file_path)
                    if file_has_document_environment(file_path):
                        root_tex_files.append(file_path)
        initial_files = root_tex_files if len(root_tex_files) > 0 else all_tex_files

    initial_files = [file_path for file_path in initial_files if not should_ignore_file(file_path, ignore_specs)]

    collected = []
    seen = set()

    def visit(file_path):
        file_path = os.path.normpath(file_path)
        if should_ignore_file(file_path, ignore_specs):
            return
        if file_path in seen:
            return
        seen.add(file_path)
        collected.append(file_path)

        try:
            with open(file_path) as handle:
                content = handle.read()
        except Exception:
            return

        for node in lp.iter_nodes(content):
            if not isinstance(node, lp.LatexMacroNode) or node.macroname not in {"input", "include"}:
                continue
            arguments = lp.argument_groups(node)
            if not arguments:
                continue
            target = lp.group_contents(arguments[-1], content)
            included_file = resolve_included_file(file_path, target, root_dir=root_dir)
            if included_file is not None:
                visit(included_file)

    for file_path in initial_files:
        visit(file_path)

    return collected


def strip_comment_from_line(line):
    return lp.split_comment(line)[0]


def split_comment_from_line(line):
    return lp.split_comment(line)


def mask_false_sentence_ends(text):
    masked = text
    for abbreviation in COMMON_SENTENCE_ABBREVIATIONS:
        masked = re.sub(r"\b%s\.(?=\s|$)" % re.escape(abbreviation), abbreviation + "§", masked, flags=re.IGNORECASE)
    masked = re.sub(r"(?<!\w)[A-Za-z]\.(?=\s|$)", lambda match: match.group(0)[:-1] + "§", masked)
    return masked


def next_file(file):
    global tex, tex_lines, tex_lines_clean, tex_lines_math_masked, tex_lines_math_texttt_masked, in_env, envs, is_document_root, current_file_path
    try:
        tex = open(file).read()
    except Exception:
        raise RuntimeError("Could not open '%s'" % file)

    current_file_path = file
    is_document_root = bool(lp.environment_nodes(tex, "document"))

    tex_lines = tex.split("\n")
    tex_lines_clean = tex.split("\n")
    tex_lines_math_masked = tex.split("\n")
    tex_lines_math_texttt_masked = tex.split("\n")
    in_env = {}
    envs = {}


def preprocess():
    global tex_lines_clean, tex_lines_math_masked, tex_lines_math_texttt_masked
    line_starts = [0]
    line_starts.extend(match.end() for match in re.finditer("\n", tex))
    line_count = len(tex_lines)
    tex_lines_clean = strip_tex_comments(tex).split("\n")
    for node in lp.environment_nodes(tex):
        name = node.environmentname.rstrip("*")
        start = bisect_right(line_starts, node.pos) - 1
        end = bisect_right(line_starts, node.pos + node.len - 1) - 1
        envs.setdefault(name, []).append((start, end))
        lines = in_env.setdefault(name, [False] * line_count)
        for line in range(start, max(start + 1, end)):
            lines[line] = True
    if "comment" in in_env:
        for i in range(len(tex_lines_clean)):
            if in_env["comment"][i]:
                tex_lines_clean[i] = ""
    tex_lines_math_masked = mask_math_in_lines(tex_lines_clean)
    tex_lines_math_texttt_masked = [
        mask_spans(line, get_command_brace_spans(line, "texttt"))
        for line in tex_lines_math_masked
    ]


def in_any_env(line):
    for e in in_env:
        if in_env[e][line]:
            return True
    return False


def in_any_float(line):
    for f in FLOAT_ENVS:
        if f in in_env and in_env[f][line]:
            return True
    return False


def in_table(line):
    return (
        ("table" in in_env and in_env["table"][line])
        or ("tabular" in in_env and in_env["tabular"][line])
        or ("longtable" in in_env and in_env["longtable"][line])
    )


def in_code(line):
    if "lstlisting" in in_env:
        return in_env["lstlisting"][line]
    return False


def in_comment(line):
    if "comment" in in_env:
        return in_env["comment"][line]
    return False


def in_list(line):
    for env in ["itemize", "enumerate", "compactitem", "compactenum", "description"]:
        if env in in_env and in_env[env][line]:
            return True
    return False


def in_equation(line):
    if "equation" in in_env and in_env["equation"][line]:
        return True
    if "multline" in in_env and in_env["multline"][line]:
        return True
    if "align" in in_env and in_env["align"][line]:
        return True
    if "eqnarray" in in_env and in_env["eqnarray"][line]:
        return True

    return False


def normalize_title(title):
    return re.sub("\\s+", " ", title.strip()).lower()


def get_section_entries():
    entries = []
    for node in lp.iter_nodes(tex):
        if not isinstance(node, lp.LatexMacroNode) or node.macroname not in {
            "section", "subsection", "subsubsection", "paragraph"
        }:
            continue
        args = lp.argument_groups(node)
        if not args:
            continue
        title_arg = args[-1]
        line = tex.count("\n", 0, node.pos)
        line_start = tex.rfind("\n", 0, node.pos) + 1
        entries.append({
            "line": line,
            "level": node.macroname,
            "title": lp.group_contents(title_arg, tex).strip(),
            "span": (node.pos - line_start, node.pos + node.len - line_start),
            "starred": "*" in tex[node.pos:title_arg.pos],
        })
    return entries


def extract_section_ranges():
    entries = [e for e in get_section_entries() if e["level"] == "section"]
    appendix_nodes = lp.macro_nodes(tex, "appendix")
    appendix_line = tex.count("\n", 0, appendix_nodes[0].pos) if appendix_nodes else None
    ranges = []
    for idx, entry in enumerate(entries):
        start = entry["line"] + 1
        end = len(tex_lines)
        for nxt in entries[idx + 1:]:
            end = nxt["line"]
            break
        ranges.append({
            "title": entry["title"],
            "line": entry["line"],
            "span": entry["span"],
            "starred": entry["starred"],
            "in_appendix": appendix_line is not None and entry["line"] > appendix_line,
            "start": start,
            "end": end
        })
    return ranges


def count_sentences(text):
    stripped = text.strip()
    if not stripped:
        return 0
    cleaned = re.sub(r"\\[A-Za-z@]+\*?(?:\[[^\]]*\])?(?:\{[^{}]*\})?", " ", stripped)
    cleaned = mask_false_sentence_ends(cleaned)
    return len(SENTENCE_END_RE.findall(cleaned))


def is_paragraph_content(line):
    stripped = line.strip()
    if not stripped:
        return False
    if stripped.startswith("%"):
        return False
    if stripped in ["{", "}"]:
        return False
    if re.match("\\\\(section|subsection|subsubsection|paragraph|begin|end|item|label|caption|centering|bibliography|bibliographystyle|appendix|FloatBarrier|clearpage|cleardoublepage|maketitle|title|author|date|thanks|if|else|fi|newcommand|renewcommand|providecommand|definecolor|newlength|setlength|AtBeginDocument)\\b", stripped):
        return False
    return True


def get_paragraphs(start=0, end=None):
    if end is None:
        end = len(tex_lines_clean)
    paragraphs = []
    para_start = None
    para_lines = []
    for idx in range(start, end):
        if "document" in in_env and not in_env["document"][idx]:
            continue
        stripped = tex_lines_clean[idx].strip()
        if stripped.startswith("%"):
            continue
        if in_code(idx) or in_equation(idx) or in_any_float(idx):
            if para_lines:
                paragraphs.append((para_start, idx, " ".join(para_lines).strip()))
                para_start = None
                para_lines = []
            continue
        item_match = re.match(r"\\item(?:\s*\[[^\]]+\])?\s*(.*)", stripped)
        if item_match:
            if para_lines:
                paragraphs.append((para_start, idx, " ".join(para_lines).strip()))
            para_start = idx
            para_lines = [item_match.group(1).strip()]
            continue
        if is_paragraph_content(tex_lines_clean[idx]):
            if para_start is None:
                para_start = idx
            para_lines.append(stripped)
        else:
            if para_lines:
                paragraphs.append((para_start, idx, " ".join(para_lines).strip()))
                para_start = None
                para_lines = []
    if para_lines:
        paragraphs.append((para_start, end, " ".join(para_lines).strip()))
    return paragraphs


def get_math_spans(line):
    return [
        (node.pos, node.pos + node.len, lp.math_contents(node, line))
        for node in lp.math_nodes(line)
        if node.displaytype == "inline"
    ]


def mask_spans(line, spans):
    if not spans:
        return line
    chars = list(line)
    for start, end in spans:
        for pos in range(max(0, start), min(len(chars), end)):
            chars[pos] = " "
    return "".join(chars)


def get_inline_math_spans(line):
    return [
        (node.pos, node.pos + node.len)
        for node in lp.math_nodes(line)
        if node.displaytype == "inline"
    ]


def get_command_brace_spans(line, command):
    return [
        (node.pos, node.pos + node.len)
        for node in lp.macro_nodes(line, command)
    ]


def mask_math_in_lines(lines):
    text = "\n".join(lines)
    chars = list(text)
    for node in lp.math_nodes(text):
        for index in range(node.pos, node.pos + node.len):
            if chars[index] != "\n":
                chars[index] = " "
    return "".join(chars).split("\n")


def mask_inline_math(line):
    return mask_spans(line, get_inline_math_spans(line))


def mask_inline_math_and_texttt(line):
    spans = get_inline_math_spans(line)
    spans.extend(get_command_brace_spans(line, "texttt"))
    return mask_spans(line, spans)

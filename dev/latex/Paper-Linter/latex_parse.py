from pylatexenc.latexwalker import (
    LatexCommentNode,
    LatexEnvironmentNode,
    LatexGroupNode,
    LatexMacroNode,
    LatexMathNode,
    LatexWalker,
)


def parse_nodes(text):
    return LatexWalker(text, tolerant_parsing=True).get_latex_nodes()[0]


def walk_nodes(nodes):
    stack = list(reversed(nodes or []))
    while stack:
        node = stack.pop()
        yield node
        children = list(getattr(node, "nodelist", None) or [])
        nodeargd = getattr(node, "nodeargd", None)
        if nodeargd is not None:
            children.extend(arg for arg in nodeargd.argnlist if arg is not None)
        stack.extend(reversed(sorted(children, key=lambda child: child.pos)))


def iter_nodes(text):
    return walk_nodes(parse_nodes(text))


def node_source(node, text):
    return text[node.pos:node.pos + node.len]


def group_contents(node, text):
    if not isinstance(node, LatexGroupNode):
        return ""
    return text[node.pos + 1:node.pos + node.len - 1]


def read_group(text, pos):
    if pos >= len(text) or text[pos] != "{":
        return None, pos
    nodes, _, _ = LatexWalker(text, tolerant_parsing=True).get_latex_nodes(
        pos=pos, read_max_nodes=1
    )
    if not nodes or not isinstance(nodes[0], LatexGroupNode):
        return None, pos
    end = nodes[0].pos + nodes[0].len
    group = text[pos:end]
    if not group.endswith("}"):
        return None, pos
    return group, end


def argument_groups(node):
    nodeargd = getattr(node, "nodeargd", None)
    if nodeargd is None:
        return []
    return [arg for arg in nodeargd.argnlist if isinstance(arg, LatexGroupNode)]


def environment_nodes(text, name=None):
    return [
        node for node in iter_nodes(text)
        if isinstance(node, LatexEnvironmentNode)
        and (name is None or node.environmentname.rstrip("*") == name)
    ]


def macro_nodes(text, name=None):
    return [
        node for node in iter_nodes(text)
        if isinstance(node, LatexMacroNode)
        and (name is None or node.macroname == name)
    ]


def math_nodes(text):
    return [node for node in iter_nodes(text) if isinstance(node, LatexMathNode)]


def environment_contents(node, text):
    if not node.nodelist:
        return ""
    start = min(child.pos for child in node.nodelist)
    end = max(child.pos + child.len for child in node.nodelist)
    return text[start:end]


def math_contents(node, text):
    left, right = node.delimiters
    return text[node.pos + len(left):node.pos + node.len - len(right)]


def strip_comments(text):
    chars = list(text)
    for node in iter_nodes(text):
        if isinstance(node, LatexCommentNode):
            for index in range(node.pos, node.pos + node.len):
                if chars[index] != "\n":
                    chars[index] = " "
    return "".join(chars)


def split_comment(text):
    for node in iter_nodes(text):
        if isinstance(node, LatexCommentNode):
            return text[:node.pos], text[node.pos:]
    return text, ""


def plain_text(text, skip_environments=()):
    skip_macros = {
        "label", "ref", "eqref", "pageref", "nameref", "autoref",
        "url", "includegraphics", "footnote",
    }

    def collect(nodes):
        parts = []
        for node in nodes or []:
            if isinstance(node, (LatexCommentNode, LatexMathNode)):
                continue
            if isinstance(node, LatexEnvironmentNode):
                if node.environmentname.rstrip("*") in skip_environments:
                    continue
                parts.append(collect(node.nodelist))
            elif isinstance(node, LatexMacroNode):
                name = node.macroname
                if name.lower() in skip_macros or name.lower().startswith("cite"):
                    continue
                args = argument_groups(node)
                if name == "href":
                    args = args[-1:]
                parts.extend(collect(arg.nodelist) for arg in args)
            elif isinstance(node, LatexGroupNode):
                parts.append(collect(node.nodelist))
            else:
                parts.append(node_source(node, text))
        return "".join(parts)

    return collect(parse_nodes(text)).replace(r"\&", "&").replace(r"\%", "%").replace(r"\_", "_").replace("~", " ")

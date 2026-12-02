from pathlib import Path
import sys
import tempfile


HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import checks
import glossary_symbols as gs
import math_symbol_parser as msp
import options_settings as opts
import paperlint_actions as actions
import paperlint_counts as counts
import tex_structure as ts


def test_preferred_terminology_pass_texts_do_not_change():
    pass_texts = [
        "The exterior region connects to the interior region.",
        "Exterior regions interact with damping plate hardware.",
    ]

    for text in pass_texts:
        updated, span = actions.preferred_terminology_line(text)
        assert updated == text
        assert span is None


def test_preferred_terminology_fail_texts_are_rewritten():
    fail_to_expected = {
        "The external region connects to the internal region.": "The exterior region connects to the interior region.",
        "These external regions interact with reaction plate hardware.": "These exterior regions interact with damping plate hardware.",
        "External region, internal region, reaction plate.": "Exterior region, interior region, damping plate.",
    }

    for original, expected in fail_to_expected.items():
        updated, span = actions.preferred_terminology_line(original)
        assert updated == expected
        assert span == (0, len(original))


def test_acronym_glossary_format_rewrites_global_and_contextual_commands():
    line = (
        r"\newsym{key}{x}{Uses \gls{acr-wec} and \acrlong{acr-mdo}} "
        r"\caption{A \gls{acr-pto}} "
        r"\section{The \gls{acr-wec}} "
        r"Text \acrshort{acr-rm3}."
    )

    updated, span = actions.acronym_glossary_format_line(line)

    assert updated == (
        r"\newsym{key}{x}{Uses \glsxtrshort{acr-wec} and \glsxtrlong{acr-mdo}} "
        r"\caption{A \glsxtrshort{acr-pto}} "
        r"\section{The \glsxtrshort{acr-wec}} "
        r"Text \glsxtrshort{acr-rm3}."
    )
    assert span == (0, len(line))


def test_acronym_glossary_format_preserves_gls_outside_contexts():
    line = r"Text \gls{acr-wec} and \glsxtrshort{acr-mdo}."

    updated, span = actions.acronym_glossary_format_line(line)

    assert updated == line
    assert span is None


def test_symbol_to_glossary_label_prime_and_star_cases():
    assert gs.symbol_to_glossary_label("p^{'}_F") == "sym-p-prime-F"
    assert gs.symbol_to_glossary_label(r"p_\prime_F") == "sym-p-prime-F"
    assert gs.symbol_to_glossary_label(r"a_{\mu^*\nu^*}") == "sym-a-mu-star-nu-star"
    assert gs.symbol_to_glossary_label(r"b_{\mu^*}") == "sym-b-mu-star"
    assert gs.symbol_to_glossary_label(r"\Gamma_{\mu^*}") == "sym-Gamma-mu-star"


def test_glossary_equivalence_collapses_text_and_braced_subscripts():
    assert gs._normalize_glossary_equivalence_symbol(r"F_\text{max}") == gs._normalize_glossary_equivalence_symbol(r"F_{max}")


def test_glossary_equivalence_prefers_styled_symbol():
    assert gs._prefer_glossary_symbol(r"F_{max}", r"F_\text{max}") == r"F_\text{max}"


def test_extract_math_symbols_preserves_braced_text_subscript():
    symbols = msp.extract_math_symbols(r"h_{1,\text{stiff},d}")
    assert r"h_{1,\text{stiff},d}" in symbols


def test_extract_math_symbols_preserves_braces_for_multi_char_subscript():
    symbols = msp.extract_math_symbols(r"a_{in}")
    assert r"a_{in}" in symbols


def test_missing_word_style_masks_gls_and_rewrites_plain_word():
    prose_style_for_word, styled_word_pattern = actions.collect_word_style_data(
        "Reference: \\textit{max} and max and max."
    )
    line = r"\gls{sym-max} and max should be styled."

    updated, span = actions.missing_word_style_line(
        line, prose_style_for_word, styled_word_pattern
    )

    assert r"\gls{sym-max}" in updated
    assert r"\textit{max}" in updated
    assert span == (0, len(line))


def test_missing_word_style_pass_text_already_styled():
    prose_style_for_word, styled_word_pattern = actions.collect_word_style_data(
        "Reference: \\textit{max} and max and max."
    )
    line = r"\gls{sym-max} and \textit{max} should stay styled."

    updated, span = actions.missing_word_style_line(
        line, prose_style_for_word, styled_word_pattern
    )

    assert updated == line
    assert span is None


def test_parse_glossary_entries_preserves_nested_gls_symbol_bodies():
    line1 = r"\glsxtrnewsymbol[description={},sort=sym-Lambda-gls-sym-k-index]{sym-vec-Lambda-gls-sym-k-index}{\ensuremath{\vec{\Lambda}_\gls{sym-k-index}}}"
    line2 = r"\glsxtrnewsymbol[description={}]{sym-d-gls-sym-mu-star-gls-sym-nu-star}{\ensuremath{d_{\gls{sym-mu}^*,\gls{sym-nu}^*}}}"

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "symbols.tex"
        path.write_text(line1 + "\n" + line2 + "\n")
        entries = msp.parse_glossary_entries(path)

    symbols = {symbol for _, symbol, _ in entries}
    assert r"\vec{\Lambda}_\gls{sym-k-index}" in symbols
    assert r"d_{\gls{sym-mu}^*,\gls{sym-nu}^*}" in symbols


def test_collect_tex_files_finds_nested_includes_with_root_fallback():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        main = root / "main.tex"
        section = root / "sections" / "sec1.tex"
        grand = root / "appendix-note.tex"

        section.parent.mkdir(parents=True)
        main.write_text("\\input{sections/sec1}\n")
        section.write_text("\\input{appendix-note}\n")
        grand.write_text("Nested include target.\n")

        files = ts.collect_tex_files(str(main))

    file_names = {Path(item).name for item in files}
    assert "main.tex" in file_names
    assert "sec1.tex" in file_names
    assert "appendix-note.tex" in file_names


def test_replace_glossary_refs_replaces_acronym_short_long_plural_and_possessive():
    acronym_replacements = [
        ("Wave Energy Converters", r"\glspl{acr-wec}"),
        ("Wave Energy Converter", r"\gls{acr-wec}"),
        ("WEC's", r"\gls{acr-wec}'s"),
        ("WECs", r"\glspl{acr-wec}"),
        ("WEC", r"\gls{acr-wec}"),
    ]
    line = "WEC WECs WEC's Wave Energy Converter Wave Energy Converters"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == (
        r"\gls{acr-wec} \glspl{acr-wec} \gls{acr-wec}'s "
        r"\gls{acr-wec} \glspl{acr-wec}"
    )
    assert count == 5


def test_replace_glossary_refs_does_not_replace_wec_in_wec_sim():
    acronym_replacements = [("WEC", r"\gls{acr-wec}")]
    line = "WEC-Sim is a simulation tool used alongside the WEC controller."

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert "WEC-Sim" in updated
    assert r"\gls{acr-wec}-Sim" not in updated
    assert updated == "WEC-Sim is a simulation tool used alongside the \\gls{acr-wec} controller."
    assert count == 1


def test_replace_glossary_refs_skips_requirement_and_url_commands():
    acronym_replacements = [("WEC", r"\gls{acr-wec}")]
    line = r"\requirement{WEC_float_diam} and \url{https://example.com/WEC} but WEC here"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert r"\requirement{WEC_float_diam}" in updated
    assert r"\url{https://example.com/WEC}" in updated
    assert updated.endswith(r"but \gls{acr-wec} here")
    assert count == 1


def test_replace_glossary_refs_skips_acronyms_inside_href_commands():
    acronym_replacements = [("WEC", r"\gls{acr-wec}")]
    line = r"\href{https://example.com/WEC}{WEC documentation} and WEC here"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert r"\href{https://example.com/WEC}{WEC documentation}" in updated
    assert updated.endswith(r"and \gls{acr-wec} here")
    assert count == 1


def test_replace_glossary_refs_preserves_newsym_key_but_replaces_other_arguments():
    line = r"\newsym{WEC}{WEC}{WEC description}"
    acronym_replacements = [("WEC", r"\gls{acr-wec}")]

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == r"\newsym{WEC}{\gls{acr-wec}}{\gls{acr-wec} description}"
    assert count == 2


def test_replace_glossary_refs_preserves_newsym_key_for_symbol_replacements():
    line = r"\newsym{x}{x}{x}"
    replacements = {msp.symbol_key(msp.canonicalize_symbol("x")): "sym-x"}

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        replacements,
        equation_line=True,
    )

    assert updated == r"\newsym{x}{\gls{sym-x}}{\gls{sym-x}}"
    assert count == 2


def test_replace_glossary_refs_does_not_replace_inside_gls_calls():
    line = r"\gls{sym-hat-X-PTO} and PTO"
    acronym_replacements = [("PTO", r"\gls{acr-pto}")]

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == r"\gls{sym-hat-X-PTO} and \gls{acr-pto}"
    assert count == 1


def test_replace_glossary_refs_does_not_replace_inside_nested_gls_calls():
    line = r"\gls{sym-outer-\gls{sym-inner-PTO}} and PTO"
    acronym_replacements = [("PTO", r"\gls{acr-pto}")]

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == r"\gls{sym-outer-\gls{sym-inner-PTO}} and \gls{acr-pto}"
    assert count == 1


def test_read_acronym_replacements_accepts_multiple_seed_files():
    with tempfile.TemporaryDirectory() as tmp:
        first = Path(tmp) / "acronyms.tex"
        second = Path(tmp) / "more-acronyms.tex"
        first.write_text(r"\newabbreviation{acr-wec}{WEC}{Wave Energy Converter}" + "\n")
        second.write_text(r"\newabbreviation{acr-mdo}{MDO}{Multidisciplinary Design Optimization}" + "\n")

        replacement_map = dict(gs.read_acronym_replacements([first, second]))

    assert replacement_map["WEC"] == r"\gls{acr-wec}"
    assert replacement_map["MDO"] == r"\gls{acr-mdo}"


def test_read_glossary_replacements_accepts_multiple_paths():
    with tempfile.TemporaryDirectory() as tmp:
        first = Path(tmp) / "first"
        second = Path(tmp) / "second"
        first.mkdir()
        second.mkdir()
        (first / "symbols.tex").write_text(r"\newsym{first}{x}{}" + "\n")
        (second / "symbols.tex").write_text(r"\newsym{second}{y}{}" + "\n")

        replacements = gs.read_glossary_replacements([first, second])

    assert replacements[msp.symbol_key(msp.canonicalize_symbol("x"))] == "sym-first"
    assert replacements[msp.symbol_key(msp.canonicalize_symbol("y"))] == "sym-second"


def test_params_accept_multiple_glossary_paths_and_seed_files():
    with tempfile.TemporaryDirectory() as tmp:
        params = Path(tmp) / "params.txt"
        params.write_text(
            "glossary_path=glossary\n"
            "glossary_path=second-glossary\n"
            "prefix=test:\n"
            "acronym_glossary_seed=acronyms.tex\n"
            "acronym_glossary_seed=more-acronyms.tex\n"
        )
        options = opts.parse_cli_args(
            ["paperlint.py", "main.tex", "--params", str(params)],
            checks.switch_exists,
            checks.add_categories,
            checks.remove_categories,
        )

    assert len(options["glossary_dirs"]) == 2
    assert options["glossary_dirs"][0].endswith("/glossary")
    assert len(options["acronym_glossary_seed_files"]) == 2
    assert options["check_params"]["prefix"]["prefix"] == "test:"


def test_symbol_and_acronym_replacement_checks_are_independent():
    assert checks.switch_exists("glossary-symbol-refs")
    assert checks.switch_exists("glossary-acronym-refs")
    assert not checks.switch_exists("glossary-refs")


def test_special_mathbb_superscript_is_split_from_base_symbol():
    symbols = msp.extract_math_symbols(r"\mathbb{R}^{n} \mathbb{C}^{m}")

    assert r"\mathbb{R}" in symbols
    assert r"\mathbb{C}" in symbols
    assert "n" in symbols
    assert "m" in symbols
    assert r"\mathbb{R}^{n}" not in symbols
    assert r"\mathbb{C}^{m}" not in symbols


def test_non_special_superscript_behavior_is_preserved():
    symbols = msp.extract_math_symbols(r"x^{n}")

    assert "x^n" in symbols


def test_symbol_replacement_wraps_subscript_gls_command_in_braces():
    replacements = {msp.symbol_key(msp.canonicalize_symbol("x")): "sym-x"}
    updated, count = gs.replace_glossary_refs_in_span("_x", replacements)

    assert updated == r"_{\gls{sym-x}}"
    assert count == 1


def test_symbol_replacement_wraps_superscript_gls_command_in_braces():
    replacements = {msp.symbol_key(msp.canonicalize_symbol("x")): "sym-x"}
    updated, count = gs.replace_glossary_refs_in_span("^x", replacements)

    assert updated == r"^{\gls{sym-x}}"
    assert count == 1


def test_acronym_replacement_does_not_modify_label_body():
    acronym_replacements = [
        ("meem", r"\gls{acr-meem}"),
    ]
    line = r"\label{jfm:tab:meem-eigenfunctions}"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == line
    assert count == 0


def test_symbol_replacement_does_not_modify_label_body():
    replacements = {msp.symbol_key(msp.canonicalize_symbol("x")): "sym-x"}
    line = r"\label{tab:x-results}"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        replacements,
        equation_line=False,
    )

    assert updated == line
    assert count == 0


def test_theorem_prose_not_treated_as_equation_context():
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "main.tex"
        path.write_text(
            "\\begin{theorem}\n"
            "a implies b.\n"
            "\\end{theorem}\n"
            "\\begin{equation}\n"
            "a=b\n"
            "\\end{equation}\n"
        )

        ts.next_file(str(path))
        ts.preprocess()

    assert ts.in_equation(1) is False
    assert ts.in_equation(4) is True


def test_multline_is_treated_as_equation_context_for_symbol_replacement():
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "main.tex"
        path.write_text(
            "\\begin{multline}\n"
            "x + y = z\\\\\n"
            "\\end{multline}\n"
        )

        ts.next_file(str(path))
        ts.preprocess()
        replacements = {msp.symbol_key(msp.canonicalize_symbol("x")): "sym-x"}
        updated, count = gs.replace_glossary_refs_in_line(
            ts.tex_lines[1],
            replacements,
            equation_line=ts.in_equation(1),
        )

    assert ts.in_equation(1) is True
    assert updated == r"\gls{sym-x} + y = z\\"
    assert count == 1


def test_acronym_replacement_does_not_modify_includegraphics_body():
    acronym_replacements = [
        ("wec", r"\gls{acr-wec}"),
    ]
    line = r"\includegraphics{figs/wec-overview}"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == line
    assert count == 0


def test_symbol_replacement_does_not_modify_includegraphics_body():
    replacements = {msp.symbol_key(msp.canonicalize_symbol("x")): "sym-x"}
    line = r"\includegraphics{x-plot}"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        replacements,
        equation_line=True,
    )

    assert updated == line
    assert count == 0


def test_read_acronym_replacements_emits_single_backslash_commands():
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "acronyms.tex"
        path.write_text("\\newabbreviation{acr-wec}{WEC}{Wave Energy Converter}\n")
        replacements = gs.read_acronym_replacements(str(path))

    replacement_map = dict(replacements)
    assert replacement_map["WEC"] == r"\gls{acr-wec}"
    assert replacement_map["WECs"] == r"\glspl{acr-wec}"


def test_read_acronym_replacements_includes_long_short_combo():
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "acronyms.tex"
        path.write_text("\\newabbreviation{acr-wec}{WEC}{Wave Energy Converter}\n")
        replacements = gs.read_acronym_replacements(str(path))

    replacement_map = dict(replacements)
    assert replacement_map["Wave Energy Converter (WEC)"] == r"\gls{acr-wec}"
    assert replacement_map["Wave Energy Converters (WECs)"] == r"\glspl{acr-wec}"


def test_replace_acronym_long_short_combo_with_single_call():
    acronym_replacements = [
        ("Wave Energy Converters (WECs)", r"\glspl{acr-wec}"),
        ("Wave Energy Converter (WEC)", r"\gls{acr-wec}"),
        ("WEC", r"\gls{acr-wec}"),
        ("Wave Energy Converter", r"\gls{acr-wec}"),
    ]
    line = "A Wave Energy Converter (WEC) is tested."

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == r"A \gls{acr-wec} is tested."
    assert count == 1


def test_acronym_replacement_does_not_modify_documentclass_body():
    acronym_replacements = [
        ("wec", r"\gls{acr-wec}"),
    ]
    line = r"\documentclass[wec-option]{article-wec}"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == line
    assert count == 0


def test_symbol_replacement_does_not_modify_documentclass_body():
    replacements = {msp.symbol_key(msp.canonicalize_symbol("x")): "sym-x"}
    line = r"\documentclass{xclass}"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        replacements,
        equation_line=True,
    )

    assert updated == line
    assert count == 0


def test_acronym_replacement_does_not_modify_title_body():
    acronym_replacements = [
        ("WEC", r"\gls{acr-wec}"),
    ]
    line = r"\title{A WEC Design Study}"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == line
    assert count == 0


def test_acronym_replacement_does_not_modify_shorttitle_body():
    acronym_replacements = [
        ("WEC", r"\gls{acr-wec}"),
    ]
    line = r"\shorttitle{WEC Optimization}"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == line
    assert count == 0


def test_acronym_replacement_does_not_modify_author_body_or_optional_arg():
    acronym_replacements = [
        ("WEC", r"\gls{acr-wec}"),
    ]
    line = r"\author[WEC Team]{Wave Energy Converter Group}"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == line
    assert count == 0


def test_acronym_replacement_does_not_modify_affiliation_body_or_optional_arg():
    acronym_replacements = [
        ("WEC", r"\gls{acr-wec}"),
    ]
    line = r"\affiliation[WEC Lab]{Wave Energy Converter Institute}"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == line
    assert count == 0


def test_acronym_replacement_does_not_modify_ref_command_body():
    acronym_replacements = [
        ("WEC", r"\gls{acr-wec}"),
    ]
    line = r"See \nameref{WEC-overview} and \cref{WEC-fig}."

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == line
    assert count == 0


def test_acronym_replacement_does_not_modify_citation_command_body():
    acronym_replacements = [
        ("WEC", r"\gls{acr-wec}"),
    ]
    line = r"See \cite{WEC-overview,other-key}, \citet[Sec.~2]{WEC-paper}, and \citep[cf.][p.~4]{WEC-study}."

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == line
    assert count == 0


def test_acronym_replacement_does_not_modify_declare_figure_options_body():
    acronym_replacements = [
        ("WEC", r"\gls{acr-wec}"),
    ]
    line = r"\DeclareFigureOptions{aor:figs/from-matlab/cost_vs_N_WEC.pdf}{\linewidth}{\linewidth}"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        {},
        acronym_replacements=acronym_replacements,
        equation_line=False,
    )

    assert updated == line
    assert count == 0


def test_symbol_replacement_preserves_spaced_control_sequence_in_exponent():
    replacements = {msp.symbol_key(msp.canonicalize_symbol("c")): "sym-c"}
    line = r"$a_b^{\ c}$"

    updated, count = gs.replace_glossary_refs_in_line(
        line,
        replacements,
        equation_line=False,
    )

    assert updated == line
    assert count == 0


def test_extract_math_symbols_preserves_spaced_control_sequence_superscript():
    symbols = msp.extract_math_symbols(r"\vec{c}_p^{ \ e}")

    assert r"\vec{c}_p^{\ e}" in symbols
    assert r"\vec{c}_p^\e" not in symbols


def _load_tex(path, text):
    path.write_text(text)
    ts.next_file(str(path))
    ts.preprocess()


def _document(body):
    return "\\begin{document}\n" + body + "\n\\end{document}\n"


def test_count_category_contains_submission_checks():
    expected = {
        "abstract-word-count",
        "total-word-count",
        "highlights-count",
        "citation-count",
        "keyword-count",
        "graphical-abstract-size",
    }

    assert checks.switch_exists("count")
    assert set(checks.expand_switch_to_checks("count")) == expected


def test_abstract_word_count_enforces_limit_and_accepts_boundary():
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "main.tex"
        _load_tex(path, _document(r"\begin{abstract}" + "word " * 250 + r"\end{abstract}"))
        assert counts.check_abstract_word_count() == []

        _load_tex(path, _document(r"\begin{abstract}" + "word " * 251 + r"\end{abstract}"))
        assert counts.check_abstract_word_count()[0][1] == "Abstract has 251 words (limit: 250)"


def test_total_word_count_includes_inputs_but_excludes_floats_references_and_appendix():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        path = root / "main.tex"
        (root / "section.tex").write_text("extra ")
        body = (
            "word " * 3999
            + r"\begin{figure}\caption{" + "caption " * 50 + r"}\end{figure}"
            + r"\input{section}"
            + r"\bibliography{references}"
        )
        _load_tex(path, _document(body))
        assert counts.check_total_word_count() == []

        _load_tex(path, _document("word " * 3999))
        assert counts.check_total_word_count()[0][1].startswith("Document has 3999 words")


def test_highlights_check_bullet_count_and_character_limit():
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "main.tex"
        highlights = r"\begin{highlights}\item One\item Two\end{highlights}"
        _load_tex(path, _document(highlights))
        assert counts.check_highlights_limits()[0][1] == "Highlights contain 2 bullets (required range: 3-5)"

        highlights = r"\begin{highlights}\item One\item Two\item Three\end{highlights}"
        _load_tex(path, _document(highlights))
        assert counts.check_highlights_limits() == []

        highlights = r"\begin{highlights}\item " + "x" * 86 + r"\item Two\item Three\end{highlights}"
        _load_tex(path, _document(highlights))
        assert "Highlight bullet 1 has 86 characters" in counts.check_highlights_limits()[0][1]


def test_citation_count_counts_unique_keys():
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "main.tex"
        citations = ",".join("ref%d" % index for index in range(50))
        _load_tex(path, _document(r"\cite{" + citations + r"}\cite{ref0}"))
        assert counts.check_citation_count() == []

        citations += ",ref50"
        _load_tex(path, _document(r"\cite{" + citations + "}"))
        assert counts.check_citation_count() == [
            (-1, "Document cites 51 unique references (limit: 50)")
        ]


def test_keyword_count_enforces_six_keyword_maximum():
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "main.tex"
        keywords = r"\begin{keyword}" + r" \sep ".join("keyword%d" % n for n in range(6)) + r"\end{keyword}"
        _load_tex(path, _document(keywords))
        assert counts.check_keyword_count() == []

        keywords = r"\begin{keyword}" + r" \sep ".join("keyword%d" % n for n in range(7)) + r"\end{keyword}"
        _load_tex(path, _document(keywords))
        assert counts.check_keyword_count()[0][1] == "Keyword section has 7 keywords (required range: 1-6)"


def test_graphical_abstract_requires_landscape_minimum_dimensions_and_ratio():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        path = root / "main.tex"
        image = root / "graphic.png"

        def write_png(width, height):
            image.write_bytes(
                b"\x89PNG\r\n\x1a\n" + b"\x00" * 8
                + width.to_bytes(4, "big") + height.to_bytes(4, "big")
            )
            _load_tex(
                path,
                _document(r"\begin{graphicalabstract}\includegraphics{graphic.png}\end{graphicalabstract}"),
            )

        write_png(1328, 531)
        assert counts.check_graphical_abstract_dimensions() == []

        write_png(664, 265)
        assert counts.check_graphical_abstract_dimensions()[0][1].startswith("Graphical abstract dimensions")

        write_png(531, 1328)
        assert counts.check_graphical_abstract_dimensions()[0][1].startswith("Graphical abstract dimensions")

        write_png(1328, 600)
        assert counts.check_graphical_abstract_dimensions()[0][1].startswith("Graphical abstract dimensions")


def test_equation_format_warnings_only_match_small_fractions_and_math_powers():
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "main.tex"
        _load_tex(
            path,
            _document(r"$\frac{a}{b} + e^{x}$ and e^y" + "\n"
                      r"\begin{lstlisting}\frac{x}{y} e^z\end{lstlisting}" + "\n"
                      r"\begin{equation}e^y=\frac{x+y}{z}\end{equation}"),
        )
        fractions = counts.check_small_fraction_solidus()
        powers = counts.check_e_power_exp()

        assert len(fractions) == 1
        assert "a/b" in fractions[0][1]
        assert len(powers) == 2
        assert all("Denote powers of e" in warning[1] for warning in powers)


def test_standard_line_replacements_have_short_cases():
    cases = [
        (actions.space_before_cite_line, r"Text\cite{key}.", r"Text \cite{key}."),
        (actions.comment_has_space_line, "text% note", "text % note"),
        (actions.section_capitalization_line, r"\section{energy converter}", r"\section{Energy Converter}"),
        (actions.quotation_marks_line, 'A "quote".', "A ``quote''."),
        (actions.duplicate_word_line, "A word word.", "A word."),
        (actions.space_before_punctuation_line, "Text .", "Text."),
        (actions.multicite_line, r"\cite{one}\cite{two}", r"\cite{one,two}"),
        (actions.cite_duplicate_line, r"\cite{one,one,two}", r"\cite{one,two}"),
        (actions.brackets_space_line, "Text ( word ).", "Text (word)."),
        (actions.numerals_line, "three and twelve", "3 and 12"),
    ]

    for transform, original, expected in cases:
        assert transform(original)[0] == expected

    assert actions.space_before_cite_line(r"\etal\cite{key}")[0] == r"\etal\cite{key}"


def test_file_replacements_write_expected_text():
    cases = [
        (actions.fix_mathmode_subscripts_in_file, r"$x_{max}$", r"$x_{\text{max}}$"),
        (actions.fix_space_before_cite_in_file, r"Text\cite{key}.", r"Text \cite{key}."),
        (actions.fix_acronym_glossary_format_in_file, r"\section{A \gls{acr-wec}}", r"\section{A \glsxtrshort{acr-wec}}"),
        (actions.fix_comment_has_space_in_file, "text%note", "text %note"),
        (actions.fix_section_capitalization_in_file, r"\section{energy converter}", r"\section{Energy Converter}"),
        (actions.fix_quotation_marks_in_file, 'A "quote".', "A ``quote''."),
        (actions.fix_duplicate_words_in_file, "A word word.", "A word."),
        (actions.fix_space_before_punctuation_in_file, "Text .", "Text."),
        (actions.fix_preferred_terminology_in_file, "The external region.", "The exterior region."),
        (actions.fix_cite_duplicate_in_file, r"\cite{one,one,two}", r"\cite{one,two}"),
        (actions.fix_brackets_space_in_file, "Text ( word ).", "Text (word)."),
        (actions.fix_numerals_in_file, "three and twelve", "3 and 12"),
        (actions.fix_multicite_in_file, r"\cite{one}\cite{two}", r"\cite{one,two}"),
    ]

    with tempfile.TemporaryDirectory() as tmp:
        for index, (fix, original, expected) in enumerate(cases):
            path = Path(tmp) / ("%d.tex" % index)
            path.write_text(original)

            assert fix(path) == 1
            assert path.read_text() == expected


def test_prefix_and_unused_macro_replacements_update_files():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        path = root / "main.tex"
        path.write_text(r"\label{old:figure} See \ref{figure}.")
        assert actions.fix_prefix(path, "new:", source_prefix="old:") == 1
        assert path.read_text() == r"\label{old:figure} See \ref{new:figure}."

        path.write_text(r"\newcommand{\unused}{x}" + "\n" + "Text.")
        assert actions.fix_unused_macros_in_file(path) == 1
        assert path.read_text() == "\nText."


def test_glossary_file_replacements_cover_unused_entries_and_duplicate_symbols():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        glossary = root / "glossary"
        glossary.mkdir()
        glossary_file = glossary / "symbols.tex"
        glossary_file.write_text(
            r"\newsym{used}{x}{description}" + "\n"
            + r"\newsym{unused}{y}{description}" + "\n"
            + r"\newsym{duplicate}{x}{another description}" + "\n"
        )
        usage = root / "paper.tex"
        usage.write_text(r"\gls{sym-used} \gls{sym-duplicate}")

        assert actions.fix_glossary_unused([glossary], [root]) == 1
        assert r"\newsym{unused}" not in glossary_file.read_text()

        assert actions.fix_glossary_symbol_duplicate([glossary]) == 1
        assert r"\newsym{duplicate}{x_2}" in glossary_file.read_text()


def test_math_subscript_replacement_uses_text_for_prose_words():
    assert actions.replace_mathmode_subscripts(r"$x_{max}$") == r"$x_{\text{max}}$"


def test_count_settings_enable_the_new_rules():
    options = opts.parse_cli_args(
        ["paperlint.py", "main.tex", "--settings", str(HERE / "settings.txt")],
        checks.switch_exists,
        checks.add_categories,
        checks.remove_categories,
    )

    assert all(
        options["check_states"][name] == 1
        for name in checks.expand_switch_to_checks("count")
    )


def test_latexwalker_handles_comments_nested_groups_and_starred_environments():
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "main.tex"
        path.write_text(
            r"\section{A {nested} title}" + "\n"
            r"% \begin{equation}not math" + "\n"
            r"\begin{align*}" + "\n"
            r"x &= y" + "\n"
            r"\end{align*}" + "\n"
        )
        ts.next_file(str(path))
        ts.preprocess()

    assert ts.get_section_entries()[0]["title"] == "A {nested} title"
    assert ts.envs["align"] == [(2, 4)]
    assert ts.in_equation(3)
    assert not ts.in_equation(1)

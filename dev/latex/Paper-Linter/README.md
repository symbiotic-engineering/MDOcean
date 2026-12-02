# LaTeX Paper Linter

This script checks for common mistakes in LaTeX source files of scientific papers. 

## Usage

    python3 paperlint.py <file.tex/path> [-x <switch>] [-i <switch>] [--ignore <file-or-name>] [--settings <settings-file>] [--params <params-file>] [--output <output-file>] [--replace-glossary-refs] [--error]

Provide either a single .tex file to check or a path to recursively check all .tex files in that directory.
By default, all rules are used for checking the document.
The switches can be configured with the `-x` and `-i` parameters to exclude and include entire categories of rules or single rules. 
The include/exclude switches are evaluated in the order they are specified. 
For example, `-i typography` only activates the typography rules, whereas `-i all -x typography -i cite-space` enables all rules without the typography rules, but enables the `cite-space` rule from the typography category. 

If `--settings` is provided, switches are loaded from a settings file with lines of the form `0|1|2 <switch>` (`2` enables a check and runs its fix action when available).
If `--params` is provided, paper-specific parameters are loaded from a parameter file as `key=value` pairs.
Glossary parameters are configured in the params file as `key=value` entries:

* `glossary_path=<directory>`: repeatable path to a directory containing `\newsym` glossary files. All configured paths are searched for symbol replacements and consistency checks. The first path is used for generated symbol glossary output.
* `acronym_glossary_seed=<file>`: repeatable `.tex` file containing `\newabbreviation` entries used for acronym replacements.
* `prefix=<prefix>`: configures the reference prefix and enables generated symbol glossary output named `glossary-symbols-<prefix>-generated.tex` in the first configured `glossary_path`; a trailing colon is removed from the filename.

Glossary usage checks search the parent directory of each configured `glossary_path`, which keeps definitions and their paper source files together without requiring a second root parameter.
The `--ignore` flag can be repeated to skip specific files by path or filename.
If `--output` is provided, warnings are written to the specified file.
When `prefix` is configured, equation symbols extracted from the document are compared against every `\newsym{key}{symbol}{description}` entry in the configured `glossary_path` directories, and any symbols not yet documented there are written as new `\newsym{key}{symbol}{}` entries in the first directory. Symbols that get documented there afterwards are dropped from the generated file on the next run, and manually-added descriptions in the generated file are preserved until then.
If `--replace-glossary-refs` is provided, the linter rewrites matched math-mode symbol bodies and acronym short/long forms to `\gls{...}` references in place using the configured glossary inputs. The `glossary-symbol-refs` and `glossary-acronym-refs` checks can be configured independently with states `0`, `1`, or `2`.
The `glossary-acronym-format` check requires `\glsxtrshort` and `\glsxtrlong` instead of `\acrshort` and `\acrlong`, and requires `\glsxtrshort{acr-*}` inside `\newsym`, `\caption`, and section, subsection, subsubsection, or paragraph headings. State `2` fixes these commands automatically.
If `--error` is provided, the tool exits with error code 1 if there are warnings.

Run the linter tests from the repository root with:

    python -m pytest dev/latex/Paper-Linter/test_paperlint.py

## Warnings

Warnings are grouped in six different categories:

* General
* Count
* Typography
* Visual
* Style
* Reference

### General
This category includes general mistakes and discouraged things (switch `general`).

#### TODOs
* **Description**: Warns if the string "TODO" appears in the paper
* **Switch**: `todo`

#### Notes
* **Description**: Warns if there are `\note` or `\todo` notes in the paper
* **Switch**: `note`

#### Multiple Sentences per Line
* **Description**: Warns if there are multiple sentences per line
* **Switch**: `multiple-sentences`

#### Will Future
* **Description**: Warns if there are sentences with "will" future
* **Switch**: `will`

#### Short Forms
* **Description**: Warns if short forms, such as "can't", "shouldn't", etc., are used
* **Switch**: `short-form`

#### Numerals
* **Description**: Warns if numbers 3 to 12 are written as words instead of numbers
* **Switch**: `numeral`

#### Dead Macros
* **Description**: Warns if a defined macro is never used
* **Switch**: `unused-macro`

#### Missing Paper Components
* **Description**: Warns if required components such as Abstract, Introduction, or Conclusion are missing
* **Switch**: `required-sections`

### Count
This category includes submission length and count constraints (switch `count`).

#### Abstract Word Count
* **Description**: Warns if the abstract exceeds 250 words
* **Switch**: `abstract-word-count`

#### Total Word Count
* **Description**: Warns if the document has fewer than 4000 or more than 6000 words, excluding captions, references, and appendices
* **Switch**: `total-word-count`

#### Highlights
* **Description**: Warns if there are not 3-5 bullets or any bullet exceeds 85 characters
* **Switch**: `highlights-count`

#### Citation Count
* **Description**: Warns if the document cites more than 50 unique references
* **Switch**: `citation-count`

#### Keyword Count
* **Description**: Warns if the keyword section has fewer than 1 or more than 6 keywords
* **Switch**: `keyword-count`

#### Graphical Abstract Size
* **Description**: Warns if the graphical abstract is not landscape with a 1328:531 aspect ratio and minimum dimensions of 1328 x 531
* **Switch**: `graphical-abstract-size`


### Typography
This category includes typography-related issues, such as wrong punctuation (switch `typography`).

#### No Space before Citation
* **Description**: Warns if there is no space before a `\cite` command
* **Switch**: `cite-space`

#### Numbers in math Environment
* **Description**: Warns if the math environment is used purely to format numbers
* **Switch**: `math-numbers`

#### Small Fractions
* **Description**: Warns if a fraction of small terms uses `\frac` instead of a solidus
* **Switch**: `solidus-fraction`

#### Exponential Formatting
* **Description**: Warns if powers of `e` are written as `e^...` instead of `\exp(...)`
* **Switch**: `exp-power`

#### Math/Text Mode Mixing
* **Description**: Warns if text-like content is used inside math mode without explicit text markup
* **Switch**: `math-text-mix`

#### Mathmode Subscripts
* **Description**: Warns if prose words in math subscripts should be wrapped in `\text{...}`
* **Switch**: `mathmode-subscripts`

#### Large Numbers without siunit
* **Description**: Warns if large numbers are not formatted with the `sinuit` package
* **Switch**: `si`

#### Percentage without siunit
* **Description**: Warns if percentages are not formatted with the `siunit` package
* **Switch**: `percentage`

#### Units Formatting
* **Description**: Warns if units are attached to numbers directly or numeric units are not formatted with `siunitx`
* **Switch**: `units`

#### Wrong Quotation Marks
* **Description**: Warns if the wrong quotation marks (") are used
* **Switch**: `quotes`

#### Space before Punctuation
* **Description**: Warns if there is a space before a punctuation character
* **Switch**: `punctuation-space`

#### Unbalanced Brackets
* **Description**: Warns if the number of opening and closing brackets per line does not match
* **Switch**: `unbalanced-brackets`

#### Usage of and/or
* **Description**: Warns if "and/or" is used
* **Switch**: `and-or`

#### Ellipsis with ...
* **Description**: Warns if an ellipsis with three dots ("...") is used
* **Switch**: `ellipsis`

#### Footnote before Period
* **Description**: Warns if a footnote is before the period
* **Switch**: `footnote`

#### No Punctuation Mark at End of Line
* **Description**: Warns if a line does not end with a punctuation mark
* **Switch**: `punctuation`

#### No Space before Comment
* **Description**: Warns if there is no space before a comment
* **Switch**: `comment-space`

#### Brackets with Wrong Spacing
* **Description**: Warns if the spacing for brackets are wrong, i.e., if there is no space before an opening bracket, a space after an opening bracket, or a space before a closing bracket
* **Switch**: `bracket-spacing`

#### Acronym Capitalization
* **Description**: Warns if a (potential) acronym is not written in upper case
* **Switch**: `acronym-capitalization`

#### Inconsistent Text Style for Word
* **Description**: Warns if the same word is formatted with different text styles (e.g., `\textit` and `\texttt`)
* **Switch**: `inconsistent-textstyle`

#### Missing Text Style for Word
* **Description**: Warns if the same word is sometimes used with a text style (e.g., `\textit` and `\texttt`) and sometimes without
* **Switch**: `missing-textstyle`

#### Repeated Words
* **Description**: Warns if the same word appears twice in a row
* **Switch**: `duplicate-word`


### Visual
This category includes warning regarding code that is visually not optimal and can be improved to make the paper look better (switch `visual`).

#### hlines in Tables
* **Description**: Warns if `\hline` is used in tables instead of `\toprule`, `\midrule`, and `\bottomrule`
* **Switch**: `hline`

#### No Text between Two Headers
* **Description**: Warns if there are two section headers without text in between
* **Switch**: `two-header`

#### Single Sentence Paragraphs
* **Description**: Warns if a paragraph consists of only a single sentence
* **Switch**: `single-sentence`

#### Paragraph Structure Rule
* **Description**: Warns if a paragraph has fewer than three sentences
* **Switch**: `paragraph-length`

#### Tables with Vertical Lines
* **Description**: Warns if vertical lines are used in tables
* **Switch**: `vline`

#### Single subsection in a Section
* **Description**: Warns if a section has only one explicit subsection
* **Switch**: `single-subsection`

#### Section Length Imbalance
* **Description**: Warns if a section is extremely short or long relative to the rest of the paper
* **Switch**: `section-balance`

#### Section Structure Rule
* **Description**: Warns if a section has fewer than three paragraphs
* **Switch**: `section-length`

#### Subsection Count Sanity
* **Description**: Warns if a section has fewer than two or more than ten subsections
* **Switch**: `subsection-count`

#### Mixed Compact and Regular Lists
* **Description**: Warns if both `compactitem` and `itemize` (or `compactenum` and `enumerate`) are used
* **Switch**: `mixed-compact`

#### Center instead of \centering in Floats
* **Description**: Warns if float contents are centered with the `center` environment instead of `\centering`
* **Switch**: `float-center`

#### Usage of eqnarray instead of align Environment
* **Description**: Warns if the `eqnarray` environment is used instead of the `align` environment
* **Switch**: `eqnarray`

#### Section-Title Capitalization
* **Description**: Warns if the capitalization for section titles is wrong
* **Switch**: `capitalization`

#### Colors without Modifiers
* **Description**: Warns if a color is used without an additional (non-color) modifier such as "dashed/dotted/..."
* **Switch**: `colors`


### Style
This category includes warning of things that are discouraged or wrong for the style of an academic paper (switch `style`).

#### Wrong Appendix
* **Description**: Warns if the `appendix` environment is used instead of `\appendix`
* **Switch**: `appendix`

#### Non-generic Dimensions
* **Description**: Warns if dimension macros are used that do not always work, such as \linewidth or \textwidth
* **Switch**: `dimensions`

#### Usage of "etc"
* **Description**: Warns if "etc" is used
* **Switch**: `etc`

#### Enlarged Tables
* **Description**: Warns if `resizebox` (instead of `adjustbox`) is used for tables
* **Switch**: `resize-table`

#### Caption above Tables
* **Description**: Warns if the caption for a table is not above the table
* **Switch**: `table-top-caption`

#### Figure Alignment
* **Description**: Warns if a figure has no explicit alignment
* **Switch**: `figure-alignment`

#### Table Alignment
* **Description**: Warns if a table has no explicit alignment
* **Switch**: `table-alignment`

#### Listing Alignment
* **Description**: Warns if a listing has no explicit alignment
* **Switch**: `listing-alignment`

#### Figure without Caption
* **Description**: Warns if a figure has no caption
* **Switch**: `figure-caption`

#### Table without Caption
* **Description**: Warns if a table has no caption
* **Switch**: `table-caption`

#### Listing without Caption
* **Description**: Warns if a listing has no caption
* **Switch**: `listing-caption`

#### Float Placement Specifiers
* **Description**: Warns if floats use discouraged `[h]` or `[H]` placement specifiers
* **Switch**: `float-placement`

#### Non-inclusive Wording
* **Description**: Warns if non-inclusive terms are used (based on the [ACM Guidelines](https://www.acm.org/diversity-inclusion/words-matter))
* **Switch**: `inclusion`

#### Citation as Noun
* **Description**: Warns if a citation is used as a noun
* **Switch**: `cite-noun`

#### Multiple cite Commands
* **Description**: Warns if multiple `\cite` commands are used instead of having multiple citation keys inside one `\cite`
* **Switch**: `multiple-cites`

#### Sentence starting with a Conjunction 
* **Description**: Warns if a sentence starts with a conjunction ("And", "But", "Or")
* **Switch**: `conjunction-start`

#### Deprecated Commands
* **Description**: Warns if deprecated LaTeX commands such as `\bf`, `$$...$$`, or `\epsfig` are used
* **Switch**: `deprecated`

#### Package Conflicts
* **Description**: Warns if known conflicting packages are loaded together
* **Switch**: `package-conflict`


### References
This category includes warnings for everything related to (cross-)references (switch `reference`).

#### Figure without Label
* **Description**: Warns if a figure has no label
* **Switch**: `figure-label`

#### Table without Label
* **Description**: Warns if a table has no label
* **Switch**: `table-label`

#### Listing without Label
* **Description**: Warns if a listing has no label
* **Switch**: `listing-label`

#### Switched Order of Label and Caption in Figure
* **Description**: Warns if the label is defined before the caption inside a figure
* **Switch**: `figure-caption-order`

#### Switched Order of Label and Caption in Table
* **Description**: Warns if the label is defined before the caption inside a table
* **Switch**: `table-caption-order`

#### Switched Order of Label and Caption in Listing
* **Description**: Warns if the label is defined before the caption inside a listing
* **Switch**: `listing-caption-order`

#### Non-referenced Labels
* **Description**: Warns if there is a label defined that is never referenced
* **Switch**: `label-referenced`

#### Tabular not in Table Environment
* **Description**: Warns if a `tabular` environment is not within the `table` float
* **Switch**: `tabular-float`

#### TikZ not in Figure Environment
* **Description**: Warns if a `tikzpicture` environment is not within the `figure` float
* **Switch**: `tikz-float`

#### Code Listing not in Listing Environment
* **Description**: Warns if an `lstlisting` environment is not within the `listing` float
* **Switch**: `listing-float`

#### Duplicate Keys in Citations
* **Description**: Warns if a `cite` command has duplicate entries
* **Switch**: `cite-duplicate`

#### Empty Citation Key
* **Description**: Warns if a `cite` command is empty, i.e., has no key
* **Switch**: `cite-empty`

#### Equation Symbols Mentioned in Text
* **Description**: Warns if a symbol first used in an equation is not mentioned inline in the surrounding text
* **Switch**: `symbol-mention`

#### Glossary References
* **Description**: Warns if math symbols should be replaced with glossary references where available
* **Switch**: `glossary-refs`

#### Unused Glossary Symbols
* **Description**: Warns if a `\newsym` entry in a configured `glossary_path` is never referenced with `\gls{...}` in the parent directory of that path. Entries in the auto-generated `glossary-symbols-<paper>-generated.tex` files are skipped, since those symbols are extracted straight from bare equations and so are never yet wrapped in `\gls{...}`. Fix (`2`) deletes the unused `\newsym` entries.
* **Switch**: `glossary-unused`

#### Glossary Symbols Missing a Description
* **Description**: Warns if a `\newsym` entry is used with `\gls{...}` somewhere but has a blank description argument. Entries in the auto-generated `glossary-symbols-<paper>-generated.tex` files are skipped, since those are always written with a blank description. Fix (`2`) is not implemented.
* **Switch**: `glossary-missing-description`

#### Duplicate Glossary Symbols
* **Description**: Warns if two or more `\newsym` entries in configured `glossary_path` directories share the same symbol (second argument) under different keys. Fix (`2`) appends a `_2`, `_3`, etc. subscript to all but the first entry's symbol to make them unique.
* **Switch**: `glossary-symbol-duplicate`

#### Math Glossary Reference Coverage
* **Description**: Warns if an equation has fewer than two `\gls{...}` references or an inline/display math span has none
* **Switch**: `math-gls-coverage`

#### Prefix
* **Description**: Warns if labels and references should be prefixed according to the paper-specific parameters file
* **Switch**: `prefix`

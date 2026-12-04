/*
Section dividers for the design workflows' --help.

A design workflow's flags fall into groups that follow different naming rules, and the
rule is not guessable from a flag name alone. The headings are what make it guessable:
everything under REFOLDING carries a refold_ prefix, everything under DESIGN and
STRUCTURAL NOVELTY does not, and SITE CONFIGURATION is shared with --method fold
rather than belonging to any one step.

One line, with no embedded newline, on purpose. The help strings end in .stripIndent(),
which strips the smallest indentation found on any line, so a divider carrying its own
newlines would contribute unindented lines and flatten the whole block. As a single
line it simply takes the indentation of the ${helpSection('...')} that produced it.
*/

def helpSectionWidth() {
    return 70
}

def helpSection(String title) {
    return "--- ${title} ".padRight(helpSectionWidth(), '-')
}

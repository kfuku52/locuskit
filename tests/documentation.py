"""Read runnable examples from the maintained Markdown, without running a shell."""

import shlex
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

from markdown_it import MarkdownIt

ROOT = Path(__file__).resolve().parents[1]
ANNOTATION_TUTORIAL = ROOT / "examples" / "annotations" / "README.md"
MINIMAL_TUTORIAL = ROOT / "examples" / "minimal" / "README.md"
PLOT_TUTORIAL = ROOT / "examples" / "plots" / "README.md"
MARKDOWN = MarkdownIt("commonmark")
DOCUMENTS = sorted(
    [*ROOT.glob("*.md"), *(ROOT / "docs").rglob("*.md"), *(ROOT / "examples").rglob("*.md")]
)


@dataclass(frozen=True)
class ExampleCommand:
    line: int
    argv: tuple[str, ...]


def shell_commands(document):
    commands = []
    for token in MARKDOWN.parse(document.read_text(encoding="utf-8")):
        if token.type != "fence" or token.info.strip() not in {"bash", "sh", "shell", "console"}:
            continue
        pending = ""
        first_line = 0
        for offset, line in enumerate(token.content.splitlines()):
            if not pending:
                first_line = token.map[0] + offset + 2
            pending += line.strip().removeprefix("$ ")
            if pending.endswith("\\"):
                pending = pending[:-1] + " "
                continue
            argv = shlex.split(pending, comments=True)
            if argv:
                commands.append(ExampleCommand(first_line, tuple(argv)))
            pending = ""
        assert not pending, f"Unfinished shell continuation at {document}:{first_line}"
    return commands


def cli_commands(document, program="kffractbias"):
    commands = []
    for command in shell_commands(document):
        words = command.argv
        if words[0] == program:
            arguments = words[1:]
        elif words[:2] == ("uv", "run") and program in words:
            arguments = words[words.index(program) + 1 :]
        elif words[0] in {"python", "python3"} and words[1:3] == ("-m", program):
            arguments = words[3:]
        else:
            continue
        commands.append(ExampleCommand(command.line, arguments))
    return commands


def example_arguments(document, subcommand):
    (command,) = [command for command in cli_commands(document) if command.argv[0] == subcommand]
    return list(command.argv)


def generate_annotation_inputs(work):
    (command,) = [
        command
        for command in shell_commands(ANNOTATION_TUTORIAL)
        if command.argv[:2] == ("python", "scripts/generate_example.py")
    ]
    # Only this known synthetic generator is executed; documentation is not a shell script.
    subprocess.run(
        [sys.executable, str(ROOT / command.argv[1]), *command.argv[2:]],
        cwd=work,
        check=True,
        capture_output=True,
        text=True,
    )


def prepare_plot_example(work):
    """Substitute pytest's directory for mktemp and use the literal printf payload."""
    setup, generate, calculate, style, report = (cmd.argv for cmd in shell_commands(PLOT_TUTORIAL))
    assert setup == ("work=$(mktemp", "-d)")
    generator = "scripts/generate_plot_example.py"
    assert generate == ("python", generator, "--output-dir", "$work/inputs")
    assert calculate[:2] == ("kffractbias", "calculate")
    assert style[:2] == ("printf", r"%s\n") and style[3:] == (">", "$work/style.json")
    assert report[:2] == ("kffractbias", "report")

    def expand(args):
        return [arg.replace("$work/", f"{work}/") for arg in args]

    subprocess.run([sys.executable, ROOT / generator, *expand(generate[2:])], cwd=work, check=True)
    (work / "style.json").write_text(style[2] + "\n", encoding="utf-8")
    return expand(calculate[1:]), expand(report[1:])

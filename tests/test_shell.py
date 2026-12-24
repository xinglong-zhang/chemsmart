"""Tests for chemsmart.utils.shell."""

import os
import shutil
import subprocess
from unittest.mock import patch

import pytest

from chemsmart.utils.shell import (
    exported_variables,
    update_conda_paths,
    write_commands_after_marker,
)


class TestUpdateCondaPaths:
    @pytest.mark.parametrize(
        "line, expected",
        [
            (
                "source ~/anaconda3/etc/profile.d/conda.sh",
                "source /c/conda/etc/profile.d/conda.sh",
            ),
            ("conda activate chemsmart", "conda activate chemsmart"),
            (
                "# EXEFOLDER: ~/miniconda3/envs/pyscf-gpu/bin",
                "# EXEFOLDER: ~/miniconda3/envs/pyscf-gpu/bin",
            ),
        ],
    )
    def test_rewrites_conda_roots_only(self, line, expected):
        assert update_conda_paths(line, "/c/conda") == expected

    @pytest.mark.parametrize(
        "sourced, activated",
        (
            ("~/miniconda3", "~/miniconda3"),
            ("$HOME/anaconda3", "~/anaconda3"),
            ("/apps/conda", "/apps/conda"),
        ),
    )
    def test_environment_moves_with_its_installation(self, sourced, activated):
        text = (
            f"source {sourced}/etc/profile.d/conda.sh\n"
            f"conda activate {activated}/envs/chemsmart\n"
        )
        assert update_conda_paths(text, "/c/conda") == (
            "source /c/conda/etc/profile.d/conda.sh\n"
            "conda activate /c/conda/envs/chemsmart\n"
        )

    @pytest.mark.parametrize(
        "environment",
        ("~/.conda/envs/chemsmart", "/scratch/user/envs/pyscf-gpu"),
    )
    def test_environment_outside_the_installation_is_kept(self, environment):
        text = (
            "source ~/anaconda3/etc/profile.d/conda.sh\n"
            f"conda activate {environment}\n"
        )
        assert update_conda_paths(text, "/apps/anaconda3") == (
            "source /apps/anaconda3/etc/profile.d/conda.sh\n"
            f"conda activate {environment}\n"
        )

    @pytest.mark.parametrize(
        "folder, source_path",
        (
            ("/opt/Conda Root", '"/opt/Conda Root/etc/profile.d/conda.sh"'),
            ("/home/O'Brien/c", '"/home/O\'Brien/c/etc/profile.d/conda.sh"'),
            ("C:\\Users\\u\\c", '"C:\\Users\\u\\c/etc/profile.d/conda.sh"'),
        ),
    )
    def test_folder_the_shell_would_split_or_change_is_quoted(
        self, folder, source_path
    ):
        text = (
            "source ~/miniconda3/etc/profile.d/conda.sh  # note\n"
            "conda activate ~/miniconda3/envs/$ENV\n"
        )

        result = update_conda_paths(text, folder)

        assert result == (
            f"source {source_path}  # note\n"
            f'conda activate "{folder}/envs/$ENV"\n'
        )
        assert update_conda_paths(result, folder) == result

    @pytest.mark.parametrize("quote", ('"', "'"))
    @pytest.mark.parametrize("folder", ("/c/conda", "/opt/Conda Root"))
    def test_quoted_paths_are_replaced(self, quote, folder):
        text = (
            "source {0}{1}/etc/profile.d/conda.sh{0}\n"
            "conda activate {0}{1}/envs/chemsmart{0}\n"
        )
        assert update_conda_paths(
            text.format(quote, "/my conda"), folder
        ) == text.format(quote, folder)

    def test_path_inside_a_quoted_string(self):
        """It cannot be quoted again, so it is replaced only when it needs
        no quotes."""
        text = 'CONDA_ENV: "source ~/m/etc/profile.d/conda.sh"\n'
        assert "source /c/conda/etc" in update_conda_paths(text, "/c/conda")
        assert update_conda_paths(text, "/opt/Conda Root") == text


class TestWriteCommandsAfterMarker:
    MARKER = "#extra commands"

    def test_adds_commands_once_with_marker_indent(self):
        text = f"EXTRA_COMMANDS: |\n  {self.MARKER}\nother: 1\n"

        result = write_commands_after_marker(
            text, self.MARKER, ["export X=1", "export Y=2"]
        )

        assert result == (
            f"EXTRA_COMMANDS: |\n  {self.MARKER}\n"
            "  export X=1\n  export Y=2\nother: 1\n"
        )
        assert write_commands_after_marker(
            result, self.MARKER, ["export X=1", "export Y=2"]
        ) == (result)

    def test_commented_out_marker_does_not_count(self):
        text = f"# EXTRA_COMMANDS: |\n#     {self.MARKER}\n"
        assert (
            write_commands_after_marker(text, self.MARKER, ["export X=1"])
            == text
        )

    def test_collapses_duplicated_commands(self):
        text = (
            f"E: |\n    {self.MARKER}\n"
            + "    export X=1\n" * 7
            + "    module load foo\n"
        )

        result = write_commands_after_marker(text, self.MARKER, ["export X=1"])

        assert result.count("export X=1") == 1
        assert "    module load foo\n" in result

    @pytest.mark.parametrize(
        "root, quote",
        [
            ("~/bin/chemsmart", '"'),  # bundled template placeholder
            ("$HOME/old/checkout", ""),  # earlier install, unquoted
            ("/old checkout", '"'),
            ("/old checkout", "'"),
            ("C:\\My Files\\chemsmart", '"'),
        ],
    )
    def test_replaces_exports_of_other_install_folders(self, root, quote):
        stale = [
            f"export PATH={quote}{root}:$PATH{quote}",
            f"export PATH={quote}{root}/chemsmart/cli:$PATH{quote}",
            f"export PATH={quote}{root}/chemsmart/scripts:$PATH{quote}",
            f"export PYTHONPATH={quote}{root}:$PYTHONPATH{quote}",
        ]
        text = (
            f"E: |\n    {self.MARKER}\n"
            + "".join(f"    {line}\n" for line in stale)
            + "    export PATH=/other/tool:$PATH\n"
        )
        commands = [
            'export PATH="/pkg:$PATH"',
            'export PATH="/pkg/chemsmart/cli:$PATH"',
            'export PATH="/pkg/chemsmart/scripts:$PATH"',
            'export PYTHONPATH="/pkg:$PYTHONPATH"',
        ]

        result = write_commands_after_marker(text, self.MARKER, commands)

        assert result == (
            f"E: |\n    {self.MARKER}\n"
            + "".join(f"    {line}\n" for line in commands)
            + "    export PATH=/other/tool:$PATH\n"
        )

    @pytest.mark.parametrize(
        "line",
        (
            "export PATH=/my/tool:/old/chemsmart/cli:$PATH",
            'export PATH="/my tool:/old/chemsmart/cli:$PATH"',
            "export PATH=/old checkout/chemsmart/cli:$PATH",
        ),
    )
    def test_keeps_exports_that_are_not_only_chemsmart(self, line):
        """Such as a line that also adds the user's own folder."""
        text = f"{self.MARKER}\n{line}\n"
        assert write_commands_after_marker(
            text, self.MARKER, ["export X=1"]
        ) == (f"{self.MARKER}\nexport X=1\n{line}\n")

    def test_keeps_the_only_command_of_a_conditional(self):
        body = (
            "if [ -d /old ]; then\n"
            '    export PATH="/old/chemsmart/cli:$PATH"\n'
            "fi\n"
        )
        assert write_commands_after_marker(
            f"{self.MARKER}\n{body}", self.MARKER, ["export X=1"]
        ) == (f"{self.MARKER}\nexport X=1\n{body}")

    def test_self_heals_legacy_four_line_site_packages_block(self):
        """Re-running with the 1-line ``site-packages`` export purges a
        pre-existing 4-line ``site-packages`` block (including stale
        ``PYTHONPATH``, root ``PATH``, and ``chemsmart/cli`` ``PATH``)."""
        site_pkg = (
            "/home/user/miniconda3/envs/chemsmart/lib/python3.10/site-packages"
        )
        legacy_lines = [
            f'export PATH="{site_pkg}:$PATH"',
            f'export PATH="{site_pkg}/chemsmart/cli:$PATH"',
            f'export PATH="{site_pkg}/chemsmart/scripts:$PATH"',
            f'export PYTHONPATH="{site_pkg}:$PYTHONPATH"',
        ]
        text = (
            f"EXTRA_COMMANDS: |\n    {self.MARKER}\n"
            + "".join(f"    {line}\n" for line in legacy_lines)
            + "    export PATH=/other/tool:$PATH\n"
        )
        scripts_only = [f'export PATH="{site_pkg}/chemsmart/scripts:$PATH"']

        healed = write_commands_after_marker(text, self.MARKER, scripts_only)

        assert healed == (
            f"EXTRA_COMMANDS: |\n    {self.MARKER}\n"
            f'    export PATH="{site_pkg}/chemsmart/scripts:$PATH"\n'
            "    export PATH=/other/tool:$PATH\n"
        )
        assert "PYTHONPATH" not in healed
        assert f'export PATH="{site_pkg}:$PATH"' not in healed
        assert "chemsmart/cli" not in healed
        assert (
            write_commands_after_marker(healed, self.MARKER, scripts_only)
            == healed
        )

    def test_without_marker_or_commands_text_is_unchanged(self):
        assert (
            write_commands_after_marker("A: 1\n", self.MARKER, ["export X=1"])
            == "A: 1\n"
        )
        text = f"E: |\n  {self.MARKER}\n"
        assert write_commands_after_marker(text, self.MARKER, []) == text


class TestExportedVariables:
    ENVIRON = {"HOME": "/home/me", "PATH": "/usr/bin:/bin"}

    @pytest.mark.skipif(
        os.name == "nt" or shutil.which("bash") is None, reason="needs bash"
    )
    @pytest.mark.parametrize(
        "text",
        [
            "export PATH=$HOME/openmpi/bin:$PATH",
            "export LD_LIBRARY_PATH=/opt/lib:$LD_LIBRARY_PATH",
            "export A=/x\nexport B=${A}/bin:$A_B\nexport A=/y",
            'export A="two words" B=2; export C=3  # comment',
            "export A='x#y' B=\"k=v\" C=",
            r"export A=/scratch/my\ user",
            "export A=~/g16\nexport B=/x:~/y:$A C=/data/run~1",
            "# export A=1\nexport PATH\necho export B=1",
            "ROOT=/opt/orca\nexport A=$ROOT/bin",
            "A=/x\nB=/y\nexport B",
            "A=1 B=$A\nexport A B",
            "export A=1\nA=2",
            "PATH=/x:$PATH",
            "export A=/old\nexport A=/new B=$A",
            "export A=1; export B=$A && export C=$B",
            "A=1 true\nexport B=$A",
            "  export A=1",
        ],
    )
    def test_same_values_as_bash(self, text):
        exported = exported_variables(text, self.ENVIRON)
        names = [name for name in ("PATH", "LD_LIBRARY_PATH", *"ABC")]
        # Ask a program that the shell starts, which sees only exports.
        show = "; ".join(
            f'printf "%s\\n" "{name}=${{{name}-unset}}"' for name in names
        )
        script = f"\n\"$BASH\" --noprofile --norc -c '{show}'"
        shown = subprocess.run(
            [
                shutil.which("bash"),
                "--noprofile",
                "--norc",
                "-c",
                text + script,
            ],
            env=self.ENVIRON,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.splitlines()
        values = {**self.ENVIRON, **exported}
        assert shown[-len(names) :] == [
            f"{name}={values.get(name, 'unset')}" for name in names
        ]

    @pytest.mark.parametrize(
        "line",
        [
            "export A=$(which orca)",
            "export A=`pwd`",
            "export A=${B:-/tmp}",
            "export A='not closed",
        ],
    )
    def test_skips_lines_that_need_a_shell(self, line, caplog):
        text = f"{line}\nexport B=1"
        assert exported_variables(text, self.ENVIRON) == {"B": "1"}
        assert line in caplog.text.replace('"', "'").replace("\\", "")

    @pytest.mark.parametrize(
        "text",
        [
            "ROOT=$(dirname /opt/orca/orca)\nexport A=$ROOT/bin",
            "export A=/old\nexport A=$(pwd)",
            "export A=$(pwd) && export C=$A/bin",
        ],
    )
    def test_skips_values_that_depend_on_a_skipped_one(self, text, caplog):
        text += "\nexport B=1"
        assert exported_variables(text, self.ENVIRON) == {"B": "1"}
        assert "cannot run shell commands" in caplog.text

    def test_skipped_value_is_known_from_the_environment(self):
        """In a submitted job, the script has already run the command."""
        environ = {**self.ENVIRON, "ROOT": "/opt/orca"}
        text = "export ROOT=$(find_orca)\nexport A=$ROOT/bin"
        assert exported_variables(text, environ) == {"A": "/opt/orca/bin"}

    def test_keeps_backslashes_on_windows(self):
        with patch("platform.system", return_value="Windows"):
            assert exported_variables(r"export g16root=C:\g16", {}) == {
                "g16root": r"C:\g16"
            }

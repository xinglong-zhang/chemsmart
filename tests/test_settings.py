"""
Direct unit tests for chemsmart.settings.gaussian, covering code paths
that the extensive existing Gaussian test suite never reaches:

- GaussianProjectSettings' own default job-type-settings methods.
  Every real project in this codebase is YAML-backed
  (YamlGaussianProjectSettings), which overrides all of these methods,
  so the base implementation is otherwise never exercised.
- from_project's FileNotFoundError when a project exists in neither
  the user's nor the packaged project templates.
- GaussianProjectSettingsManager's missing-filename validation.
- YamlGaussianProjectSettingsBuilder's KeyError -> RuntimeError
  wrapping in _project_settings_for_job (only reachable if
  Settings.from_dict itself raises KeyError, since dict.get() never
  does).
"""

import os
from unittest.mock import patch

import pytest
import yaml

from chemsmart.jobs.gaussian.settings import (
    GaussianIRCJobSettings,
    GaussianJobSettings,
    GaussianQMMMJobSettings,
)
from chemsmart.settings.crest import (
    CRESTProjectSettings,
    YamlCRESTProjectSettings,
)
from chemsmart.settings.gaussian import (
    GaussianProjectSettings,
    GaussianProjectSettingsManager,
    YamlGaussianProjectSettings,
    YamlGaussianProjectSettingsBuilder,
)
from chemsmart.settings.orca import (
    ORCAProjectSettings,
    YamlORCAProjectSettings,
)
from chemsmart.settings.pyscf import (
    PySCFProjectSettings,
    YamlPySCFProjectSettings,
)
from chemsmart.settings.settings import (
    PACKAGED_CONFIG_DIR,
    MolecularProjectSettingsBuilder,
    ProjectSettings,
    ProjectSettingsManager,
)
from chemsmart.settings.user import CHEMSMARTUserSettings
from chemsmart.settings.xtb import (
    XTBProjectSettings,
    YamlXTBProjectSettings,
)
from tests.helpers import project_job_settings


class TestGaussianProjectSettingsDefaults:
    def test_main_settings_uses_functional_and_small_basis(
        self, concrete_gaussian_project_settings
    ):
        settings = concrete_gaussian_project_settings.main_settings()
        assert isinstance(settings, GaussianJobSettings)
        assert settings.functional == "b3lyp"
        assert settings.basis == "sto-3g"

    def test_opt_settings(self, concrete_gaussian_project_settings):
        settings = concrete_gaussian_project_settings.opt_settings()
        assert settings.jobtype == "opt"
        assert settings.functional == "b3lyp"
        assert settings.basis == "sto-3g"

    def test_modred_settings(self, concrete_gaussian_project_settings):
        settings = concrete_gaussian_project_settings.modred_settings()
        assert settings.jobtype == "modred"

    def test_ts_settings(self, concrete_gaussian_project_settings):
        settings = concrete_gaussian_project_settings.ts_settings()
        assert settings.jobtype == "ts"

    def test_irc_settings_returns_irc_specific_class_with_freq_disabled(
        self, concrete_gaussian_project_settings
    ):
        settings = concrete_gaussian_project_settings.irc_settings()
        assert isinstance(settings, GaussianIRCJobSettings)
        assert settings.jobtype == "irc"
        assert settings.freq is False

    def test_scan_settings_disables_freq(
        self, concrete_gaussian_project_settings
    ):
        settings = concrete_gaussian_project_settings.scan_settings()
        assert settings.jobtype == "scan"
        assert settings.freq is False

    def test_nci_settings_disables_freq(
        self, concrete_gaussian_project_settings
    ):
        settings = concrete_gaussian_project_settings.nci_settings()
        assert settings.jobtype == "nci"
        assert settings.freq is False

    def test_wbi_settings_disables_freq(
        self, concrete_gaussian_project_settings
    ):
        settings = concrete_gaussian_project_settings.wbi_settings()
        assert settings.jobtype == "wbi"
        assert settings.freq is False

    def test_sp_settings_uses_large_basis_and_disables_freq(
        self, concrete_gaussian_project_settings
    ):
        settings = concrete_gaussian_project_settings.sp_settings()
        assert settings.jobtype == "sp"
        assert settings.freq is False
        assert settings.basis == "def2tzvp"

    def test_qmmm_settings_returns_qmmm_specific_class_with_freq_disabled(
        self, concrete_gaussian_project_settings
    ):
        settings = concrete_gaussian_project_settings.qmmm_settings()
        assert isinstance(settings, GaussianQMMMJobSettings)
        assert settings.jobtype == "qmmm"
        assert settings.freq is False


class TestFromProjectNotFound:
    def test_raises_filenotfounderror_when_project_missing_everywhere(self):
        with pytest.raises(
            FileNotFoundError, match="No Gaussian project settings implemented"
        ):
            GaussianProjectSettings.from_project(
                "totally_nonexistent_project_xyz"
            )

    def test_from_packaged_project_name_returns_none_when_missing(self):
        result = GaussianProjectSettings._from_packaged_project_name(
            "totally_nonexistent_project_xyz"
        )
        assert result is None


class TestGaussianProjectSettingsManager:
    def test_none_filename_raises_value_error(self):
        with pytest.raises(ValueError, match="filename is not specified"):
            GaussianProjectSettingsManager(filename=None)


class TestYamlGaussianProjectSettingsBuilderKeyError:
    def test_from_dict_keyerror_wrapped_as_runtime_error(
        self, gaussian_yaml_settings_gas_solv
    ):
        """dict.get() itself never raises KeyError for a missing
        jobtype, so the only way to reach this wrapping is for
        Settings.from_dict to raise KeyError on a present-but-malformed
        job config."""
        builder = YamlGaussianProjectSettingsBuilder(
            filename=gaussian_yaml_settings_gas_solv
        )
        with patch.object(
            GaussianJobSettings, "from_dict", side_effect=KeyError("bad")
        ):
            with pytest.raises(RuntimeError, match="cannot be found"):
                builder._project_settings_for_job("opt")


class TestProjectSettingsBase:
    """Project lookup shared by every program through ProjectSettings."""

    PROGRAMS = [
        (GaussianProjectSettings, YamlGaussianProjectSettings),
        (ORCAProjectSettings, YamlORCAProjectSettings),
        (PySCFProjectSettings, YamlPySCFProjectSettings),
        (XTBProjectSettings, YamlXTBProjectSettings),
        (CRESTProjectSettings, YamlCRESTProjectSettings),
    ]

    @pytest.mark.parametrize("project_cls, yaml_cls", PROGRAMS)
    def test_packaged_project_is_found(self, project_cls, yaml_cls):
        with patch.object(
            project_cls, "_from_user_project_name", return_value=None
        ):
            settings = project_cls.from_project("test")
        assert isinstance(settings, yaml_cls)
        assert issubclass(project_cls, ProjectSettings)

    @pytest.mark.parametrize("project_cls, _", PROGRAMS)
    def test_packaged_projects_dir_is_the_program_template_folder(
        self, project_cls, _
    ):
        assert project_cls.packaged_projects_dir() == os.path.join(
            PACKAGED_CONFIG_DIR, project_cls.PROGRAM
        )
        assert os.path.isfile(
            os.path.join(project_cls.packaged_projects_dir(), "test.yaml")
        )

    @pytest.mark.parametrize("project_cls, _", PROGRAMS)
    def test_missing_project_names_the_program(self, project_cls, _):
        with pytest.raises(
            FileNotFoundError,
            match=f"No {project_cls.PROGRAM_NAME} project settings "
            "implemented for no_such_project_xyz",
        ):
            project_cls.from_project("no_such_project_xyz")

    @pytest.mark.parametrize("project_cls, _", PROGRAMS)
    def test_no_project_name_finds_nothing(self, project_cls, _):
        assert project_cls._from_user_project_name(None) is None
        assert project_cls._from_packaged_project_name(None) is None

    @pytest.mark.parametrize(
        "project_cls",
        [GaussianProjectSettings, ORCAProjectSettings, PySCFProjectSettings],
    )
    @pytest.mark.parametrize("project", ["defaults", "some/folder/defaults"])
    def test_defaults_file_is_not_a_project(self, project_cls, project):
        with pytest.raises(ValueError, match="is not a .* project"):
            project_cls.from_project(project)

    @pytest.mark.parametrize("project_cls, _", PROGRAMS)
    def test_every_packaged_yaml_loads_as_a_project(self, project_cls, _):
        """``chemsmart config`` copies these to the user's folder, where each
        one is offered as a project."""
        names = [
            name.removesuffix(".yaml")
            for name in os.listdir(project_cls.packaged_projects_dir())
            if name.endswith(".yaml")
        ]
        assert names
        for name in names:
            assert (
                project_cls._from_packaged_project_name(name) is not None
            ), name
            assert project_cls.from_project(name) is not None, name

    @pytest.mark.parametrize("project_cls, _", PROGRAMS)
    def test_tests_never_read_personal_projects(self, project_cls, _):
        """See the ``find_test_projects_by_name`` fixture."""
        personal_folder = CHEMSMARTUserSettings().project_settings_dir(
            project_cls.PROGRAM
        )
        with patch.object(
            project_cls, "_from_project_folder", return_value=None
        ) as load:
            with pytest.raises(FileNotFoundError):
                project_cls.from_project("no_such_project_xyz")
        folders = [call.args[0] for call in load.call_args_list]
        assert folders[-1] == project_cls.packaged_projects_dir()
        assert personal_folder not in folders

    def test_project_name_finds_the_file_in_tests_data(
        self, gaussian_yaml_settings_gas_solv
    ):
        with patch.object(
            YamlGaussianProjectSettings, "from_yaml"
        ) as from_yaml:
            GaussianProjectSettings.from_project("gas_solv")
        from_yaml.assert_called_once_with(gaussian_yaml_settings_gas_solv)

    def test_base_class_requires_a_manager(self):
        with pytest.raises(NotImplementedError, match="MANAGER_CLASS"):
            ProjectSettings._project_settings_manager("x.yaml")

    @pytest.mark.parametrize("project_cls, yaml_cls", PROGRAMS)
    def test_manager_loads_with_the_program_yaml_class(
        self, project_cls, yaml_cls
    ):
        manager = project_cls._project_settings_manager(
            os.path.join(project_cls.packaged_projects_dir(), "test.yaml")
        )
        assert isinstance(manager, ProjectSettingsManager)
        assert manager.YAML_SETTINGS_CLASS is yaml_cls
        assert isinstance(manager.create(), yaml_cls)

    def test_manager_rejects_missing_filename(self):
        with pytest.raises(ValueError, match="filename is not specified"):
            ProjectSettingsManager(filename=None)

    def test_manager_stores_absolute_path(self):
        manager = ProjectSettingsManager(filename="project.yaml")
        assert manager.filename == os.path.abspath("project.yaml")

    def test_base_manager_requires_a_yaml_class(self):
        with pytest.raises(NotImplementedError, match="YAML_SETTINGS_CLASS"):
            ProjectSettingsManager(filename="project.yaml").create()


class TestMolecularProjectSettingsBuilder:
    def test_program_must_define_how_its_yaml_is_read(self):
        builder = MolecularProjectSettingsBuilder("project.yaml")
        with pytest.raises(
            NotImplementedError,
            match="MolecularProjectSettingsBuilder defines no _read_config",
        ):
            builder._config_for_job("opt")

    def test_yaml_is_read_once_for_all_jobs(
        self, gaussian_yaml_settings_gas_solv
    ):
        builder = YamlGaussianProjectSettingsBuilder(
            gaussian_yaml_settings_gas_solv
        )
        with patch.object(
            builder, "_read_config", wraps=builder._read_config
        ) as read_config:
            project = builder.build()
        assert project.opt_settings().jobtype == "opt"
        assert project.sp_settings().jobtype == "sp"
        read_config.assert_called_once_with()

    def test_jobs_do_not_share_mutable_settings(self, write_tmp_file):
        """``opt`` and ``ts`` come from the same section of the file."""
        filename = write_tmp_file(
            "project.yaml",
            "opt:\n  basis: genecp\n  heavy_elements: ['Pd']\nsp: Null\n",
        )
        project = YamlGaussianProjectSettings.from_yaml(str(filename))
        project.opt_settings().heavy_elements.append("I")
        assert project.opt_settings().heavy_elements == ["Pd", "I"]
        assert project.ts_settings().heavy_elements == ["Pd"]


class TestProjectSectionNames:
    """``opt``/``sp`` sections and their older names ``gas``/``solv``."""

    YAML_CLASSES = [
        YamlGaussianProjectSettings,
        YamlORCAProjectSettings,
        YamlPySCFProjectSettings,
    ]
    PROJECTS = [
        (YamlGaussianProjectSettings, "gaussian_yaml_settings_gas_solv"),
        (YamlGaussianProjectSettings, "gaussian_yaml_settings_solv"),
        (YamlGaussianProjectSettings, "gaussian_yaml_settings_qmmm"),
        (YamlORCAProjectSettings, "orca_yaml_settings_gas_solv"),
        (YamlORCAProjectSettings, "orca_yaml_settings_solv"),
        (YamlPySCFProjectSettings, "pyscf_test_project_yaml"),
    ]

    @pytest.mark.parametrize("old_names", [(), ("gas",), ("solv",)])
    @pytest.mark.parametrize("yaml_cls, fixture", PROJECTS)
    def test_old_and_new_names_give_the_same_settings(
        self, yaml_cls, fixture, old_names, request, write_tmp_file
    ):
        """Files with two new names, and with one old and one new name."""
        old_file = str(request.getfixturevalue(fixture))
        with open(old_file, encoding="utf-8") as f:
            project = yaml.safe_load(f)
        assert {"gas", "solv"} <= set(project)
        for old, new in (("gas", "opt"), ("solv", "sp")):
            if old not in old_names:
                project[new] = project.pop(old)
        defaults = os.path.join(os.path.dirname(old_file), "defaults.yaml")
        if os.path.exists(defaults):
            with open(defaults, encoding="utf-8") as f:
                write_tmp_file("defaults.yaml", f.read())
        new_file = write_tmp_file("project.yaml", yaml.safe_dump(project))

        settings = project_job_settings(yaml_cls, str(new_file))
        assert settings["_opt_settings"]["jobtype"] == "opt"
        assert settings == project_job_settings(yaml_cls, old_file)

    @pytest.mark.parametrize("yaml_cls", YAML_CLASSES)
    def test_gas_and_solv_still_configure_their_jobs(
        self, yaml_cls, write_tmp_file
    ):
        """``gas`` configures every job but ``sp``, which ``solv`` does."""
        filename = write_tmp_file(
            "project.yaml",
            "gas:\n  functional: pbe0\n  basis: def2-svp\n"
            "solv:\n  functional: m062x\n  basis: def2-tzvp\n"
            "  solvent_model: smd\n  solvent_id: water\n",
        )
        settings = project_job_settings(yaml_cls, str(filename))
        sp = settings.pop("_sp_settings")
        assert (sp["functional"], sp["basis"]) == ("m062x", "def2-tzvp")
        assert (sp["solvent_model"], sp["solvent_id"]) == ("smd", "water")
        assert {"_opt_settings", "_ts_settings", "_irc_settings"} <= set(
            settings
        )
        for job, values in settings.items():
            assert values["functional"] == "pbe0", job
            assert values["basis"] == "def2-svp", job
            assert values["solvent_model"] is None, job

    @pytest.mark.parametrize("gas", ["gas: Null\n", ""])
    @pytest.mark.parametrize("yaml_cls", YAML_CLASSES)
    def test_solv_configures_all_jobs_without_gas_settings(
        self, yaml_cls, gas, write_tmp_file
    ):
        filename = write_tmp_file(
            "project.yaml",
            f"{gas}solv:\n  functional: m062x\n  basis: def2-tzvp\n"
            "  solvent_model: smd\n  solvent_id: water\n",
        )
        settings = project_job_settings(yaml_cls, str(filename))
        assert {"_opt_settings", "_ts_settings", "_sp_settings"} <= set(
            settings
        )
        for job, values in settings.items():
            assert values["functional"] == "m062x", job
            assert values["solvent_id"] == "water", job

    @pytest.mark.parametrize(
        "project, expected",
        [
            ("opt: Null\nsp:\n  basis: b\n", "all jobs use its 'sp'"),
            ("gas: Null\nsolv:\n  basis: b\n", "all jobs use its 'sp'"),
            ("sp:\n  basis: b\n", "all jobs use its 'sp'"),
            (
                "opt: Null\nsp:\n  basis: b\ntd:\n  basis: c\n",
                "all jobs except td use its 'sp'",
            ),
            ("opt:\n  basis: a\nsp:\n  basis: b\n", None),
        ],
    )
    def test_log_says_when_all_jobs_use_the_sp_settings(
        self, project, expected, write_tmp_file, caplog
    ):
        filename = write_tmp_file("project.yaml", project)
        with caplog.at_level("INFO", logger="chemsmart.jobs.settings"):
            YamlGaussianProjectSettings.from_yaml(str(filename))
        messages = [m for m in caplog.messages if "has no 'opt'" in m]
        if expected is None:
            assert messages == []
        else:
            assert len(messages) == 1
            assert expected in messages[0]

    @pytest.mark.parametrize("names", [("opt", "sp"), ("gas", "solv")])
    @pytest.mark.parametrize("yaml_cls", YAML_CLASSES)
    def test_opt_configures_all_jobs_when_sp_is_null(
        self, yaml_cls, names, write_tmp_file, caplog
    ):
        opt, sp = names
        filename = write_tmp_file(
            "project.yaml",
            f"{opt}:\n  functional: pbe0\n  basis: def2-svp\n"
            f"  solvent_model: smd\n  solvent_id: water\n{sp}: Null\n",
        )
        with caplog.at_level("INFO", logger="chemsmart.jobs.settings"):
            settings = project_job_settings(yaml_cls, str(filename))
        assert {"_opt_settings", "_ts_settings", "_sp_settings"} <= set(
            settings
        )
        for job, values in settings.items():
            assert f"_{values['jobtype']}_settings" == job
            assert values["functional"] == "pbe0", job
            assert values["solvent_id"] == "water", job
        opt_freq = settings["_opt_settings"]["freq"]
        assert settings["_sp_settings"]["freq"] == opt_freq
        messages = [m for m in caplog.messages if "has no 'sp'" in m]
        assert len(messages) == 1
        assert "all jobs use its 'opt'" in messages[0]

    def test_td_keeps_its_own_settings_when_sp_is_null(
        self, write_tmp_file, caplog
    ):
        filename = write_tmp_file(
            "project.yaml",
            "opt:\n  functional: pbe0\nsp: Null\n"
            "td:\n  functional: cam-b3lyp\n",
        )
        with caplog.at_level("INFO", logger="chemsmart.jobs.settings"):
            settings = project_job_settings(
                YamlGaussianProjectSettings, str(filename)
            )
        assert settings["_td_settings"]["functional"] == "cam-b3lyp"
        assert settings["_sp_settings"]["functional"] == "pbe0"
        assert "all jobs except td use its 'opt'" in caplog.text

    @pytest.mark.parametrize(
        "project, expected",
        [
            ("opt:\n  basis: a\n", "has no 'sp' section.*'sp: Null'"),
            ("gas:\n  basis: a\n", "has no 'sp' section.*'sp: Null'"),
            ("opt: Null\nsp: Null\n", "no settings under 'opt' or 'sp'"),
            ("opt: Null\n", "no settings under 'opt' or 'sp'"),
            ("", "no settings under 'opt' or 'sp'"),
        ],
    )
    @pytest.mark.parametrize("yaml_cls", YAML_CLASSES)
    def test_incomplete_project_is_refused(
        self, yaml_cls, project, expected, write_tmp_file
    ):
        filename = write_tmp_file("project.yaml", project)
        with pytest.raises(ValueError, match=expected):
            yaml_cls.from_yaml(str(filename))

    @pytest.mark.parametrize("old, new", [("gas", "opt"), ("solv", "sp")])
    @pytest.mark.parametrize("yaml_cls", YAML_CLASSES)
    def test_section_under_both_names_is_refused(
        self, yaml_cls, old, new, write_tmp_file
    ):
        project = {"opt": {"basis": "a"}, "sp": {"basis": "b"}, old: None}
        filename = write_tmp_file("project.yaml", yaml.safe_dump(project))
        with pytest.raises(ValueError, match=f"has both '{new}' and '{old}'"):
            yaml_cls.from_yaml(str(filename))

    @pytest.mark.parametrize(
        "project_cls",
        [GaussianProjectSettings, ORCAProjectSettings, PySCFProjectSettings],
    )
    def test_templates_use_the_new_names(self, project_cls):
        folder = project_cls.packaged_projects_dir()
        for name in os.listdir(folder):
            with open(os.path.join(folder, name), encoding="utf-8") as f:
                assert not {"gas", "solv"} & set(yaml.safe_load(f)), name

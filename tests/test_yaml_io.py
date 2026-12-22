import os

import yaml

from chemsmart.io.yaml import YAMLFile


class TestYAMLFile:
    def test_server_yaml(self, server_yaml_file):
        assert os.path.isfile(server_yaml_file)
        server_yaml = YAMLFile(filename=server_yaml_file)
        contents = server_yaml.yaml_contents_dict
        with open(server_yaml_file, encoding="utf-8") as f:
            assert contents == yaml.safe_load(f)
        # SERVER comes first, then the program sections in file order.
        assert list(contents)[0] == "SERVER"
        assert {"GAUSSIAN", "ORCA", "XTB", "CREST"} <= set(contents)
        assert contents["SERVER"]["SCHEDULER"] == "PBS"

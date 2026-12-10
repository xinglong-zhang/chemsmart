import logging

from chemsmart.utils.mixins import YAMLFileMixin

logger = logging.getLogger(__name__)


def round_trip_yaml():
    """Create a comment-preserving YAML parser and emitter for configuration."""
    from ruamel.yaml import YAML

    parser = YAML()
    parser.preserve_quotes = True
    parser.indent(mapping=4, sequence=4, offset=2)
    parser.width = 4096
    return parser


class YAMLFile(YAMLFileMixin):
    """
    A class for handling YAML files with file I/O operations.

    This class provides functionality to read and write YAML files,
    inheriting common YAML operations from YAMLFileMixin.
    """

    def __init__(self, filename):
        """
        Initialize YAMLFile with a filename.

        Args:
            filename (str): Path to the YAML file to be processed.
        """
        self.filename = filename

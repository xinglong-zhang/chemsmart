"""
Direct unit tests for chemsmart.utils.logger.

create_logger() is exercised indirectly by nearly every CLI test (it is
called on every ``chemsmart`` CLI invocation), but only with its default
arguments, and LogOnceFilter is never exercised directly at all. This
file targets the branches that integration-style CLI tests don't reach:
debug/stream toggles, logfile/errfile handler creation, the ``disable``
list, and LogOnceFilter's deduplication/formatting helpers.
"""

import logging
import sys

import pytest

from chemsmart.utils.logger import LogOnceFilter, create_logger
from tests.helpers import make_log_record


class TestLogOnceFilterFormatRecord:
    def test_formats_message_with_args(self):
        record = make_log_record("value is %s", args=("foo",))
        assert LogOnceFilter.format_record(record) == "value is foo"

    def test_formats_message_without_args(self):
        record = make_log_record("plain message")
        assert LogOnceFilter.format_record(record) == "plain message"


class TestLogOnceFilterRemoveTimestamp:
    def test_strips_leading_timestamp(self):
        message = "2026-01-01 12:00:00,123 - hello"
        assert LogOnceFilter.remove_timestamp(message) == "hello"

    def test_leaves_message_without_timestamp_unchanged(self):
        message = "hello world"
        assert LogOnceFilter.remove_timestamp(message) == "hello world"


class TestLogOnceFilterFilter:
    def test_first_occurrence_passes(self):
        log_filter = LogOnceFilter()
        assert log_filter.filter(make_log_record("hello")) is True

    def test_duplicate_message_is_filtered_out(self):
        log_filter = LogOnceFilter()
        log_filter.filter(make_log_record("hello"))
        assert log_filter.filter(make_log_record("hello")) is False

    def test_distinct_messages_both_pass(self):
        log_filter = LogOnceFilter()
        assert log_filter.filter(make_log_record("hello")) is True
        assert log_filter.filter(make_log_record("world")) is True

    def test_formatted_args_are_deduplicated(self):
        # Two records with the same msg template and args collapse to
        # the same formatted string and are deduplicated accordingly.
        log_filter = LogOnceFilter()
        log_filter.filter(make_log_record("value is %s", args=("foo",)))
        assert (
            log_filter.filter(make_log_record("value is %s", args=("foo",)))
            is False
        )


class TestCreateLogger:
    def test_defaults_set_debug_level_and_both_streams(
        self, clean_root_logger
    ):
        logger = create_logger()
        assert logger.level == logging.DEBUG
        assert any(
            isinstance(h, logging.StreamHandler) and h.stream is sys.stderr
            for h in logger.handlers
        )
        assert any(
            isinstance(h, logging.StreamHandler) and h.stream is sys.stdout
            for h in logger.handlers
        )
        assert any(isinstance(f, LogOnceFilter) for f in logger.filters)

    def test_debug_false_sets_info_level(self, clean_root_logger):
        logger = create_logger(debug=False)
        assert logger.level == logging.INFO

    @pytest.mark.parametrize("package", ["matplotlib", "h5py"])
    def test_third_party_debug_messages_are_silenced(
        self, clean_root_logger, monkeypatch, package
    ):
        third_party = logging.getLogger(package)
        # Undo what importing the CLI may already have set.
        monkeypatch.setattr(third_party, "level", logging.NOTSET)
        create_logger(debug=True)
        assert third_party.level == logging.WARNING

    def test_stream_false_omits_stdout_handler(self, clean_root_logger):
        logger = create_logger(stream=False)
        stream_handlers = [
            h for h in logger.handlers if isinstance(h, logging.StreamHandler)
        ]
        # Only the stderr handler is present. It takes warnings too, as
        # they no longer go to stdout.
        assert len(stream_handlers) == 1
        assert stream_handlers[0].stream is sys.stderr
        assert stream_handlers[0].level == logging.WARNING

    @pytest.mark.parametrize("stream", (True, False))
    def test_warning_is_shown_once_on_the_right_stream(
        self, clean_root_logger, capsys, stream
    ):
        create_logger(debug=False, stream=stream)
        logging.getLogger("chemsmart.test").warning("No structures")
        logging.getLogger("chemsmart.test").info("Reading file")
        out, err = capsys.readouterr()
        shown, other = (out, err) if stream else (err, out)
        assert shown.count("No structures") == 1
        assert "No structures" not in other
        assert ("Reading file" in out) is stream
        assert "Reading file" not in err

    def test_logfile_creates_file_handler_at_configured_level(
        self, clean_root_logger, tmp_path
    ):
        logfile = "test.log"
        logger = create_logger(
            debug=False, folder=str(tmp_path), logfile=logfile
        )

        file_handlers = [
            h for h in logger.handlers if isinstance(h, logging.FileHandler)
        ]
        assert len(file_handlers) == 1
        assert file_handlers[0].baseFilename == str(tmp_path / logfile)
        assert file_handlers[0].level == logging.INFO
        assert (tmp_path / logfile).exists()

    def test_errfile_creates_file_handler_at_warning_level(
        self, clean_root_logger, tmp_path
    ):
        errfile = "test.err"
        logger = create_logger(folder=str(tmp_path), errfile=errfile)

        file_handlers = [
            h for h in logger.handlers if isinstance(h, logging.FileHandler)
        ]
        assert len(file_handlers) == 1
        assert file_handlers[0].baseFilename == str(tmp_path / errfile)
        assert file_handlers[0].level == logging.WARNING
        assert (tmp_path / errfile).exists()

    def test_logfile_and_errfile_both_create_separate_handlers(
        self, clean_root_logger, tmp_path
    ):
        logger = create_logger(
            folder=str(tmp_path), logfile="out.log", errfile="out.err"
        )
        file_handlers = [
            h for h in logger.handlers if isinstance(h, logging.FileHandler)
        ]
        assert len(file_handlers) == 2

    def test_disable_marks_listed_loggers_disabled(self, clean_root_logger):
        module_name = "chemsmart.tests.fake_module_for_logger_test"
        try:
            create_logger(disable=[module_name])
            assert logging.getLogger(module_name).disabled is True
        finally:
            logging.getLogger(module_name).disabled = False

    def test_disable_none_defaults_to_no_modules_disabled(
        self, clean_root_logger
    ):
        # Should not raise when disable is omitted (defaults to None).
        logger = create_logger()
        assert logger is logging.getLogger()

    def test_repeated_calls_reset_handlers_and_filters(
        self, clean_root_logger
    ):
        create_logger()
        logger = logging.getLogger()
        first_handler_count = len(logger.handlers)
        first_filter_count = len(logger.filters)

        create_logger()

        assert len(logger.handlers) == first_handler_count
        assert len(logger.filters) == first_filter_count

    def test_removes_preexisting_handlers(self, clean_root_logger):
        clean_root_logger.addHandler(logging.NullHandler())
        create_logger(stream=False)
        assert not any(
            isinstance(h, logging.NullHandler)
            for h in clean_root_logger.handlers
        )

    def test_returns_root_logger(self, clean_root_logger):
        assert create_logger() is logging.getLogger()

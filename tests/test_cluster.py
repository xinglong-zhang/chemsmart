"""Tests for chemsmart.utils.cluster."""

from unittest.mock import MagicMock

import pytest
import requests

from chemsmart.utils.cluster import (
    ClusterHelper,
    is_pubchem_api_available,
    is_pubchem_network_available,
)


class FakeCompletedProcess:
    """Minimal stand-in for the Popen object returned by subprocess.Popen."""

    def __init__(self, stdout_bytes, stderr_bytes=b""):
        self._stdout_bytes = stdout_bytes
        self._stderr_bytes = stderr_bytes
        # Piped Popen chains call `.stdout.close()` on the upstream process.
        self.stdout = MagicMock()

    def communicate(self):
        return self._stdout_bytes, self._stderr_bytes


class TestClusterHelperUsername:
    """Tests for ClusterHelper._get_username."""

    def test_get_username_uses_os_getlogin(self, mocker):
        mocker.patch("os.getlogin", return_value="alice")
        helper = ClusterHelper()
        assert helper.username == "alice"

    def test_get_username_falls_back_to_whoami(self, mocker):
        mocker.patch("os.getlogin", side_effect=OSError())
        mock_popen = mocker.patch(
            "chemsmart.utils.cluster.subprocess.Popen",
            return_value=FakeCompletedProcess(b"bob\n"),
        )
        helper = ClusterHelper()
        assert helper.username == "bob"
        mock_popen.assert_called_once()


class TestClusterHelperSlurm:
    """Tests for SLURM-related job discovery."""

    def test_get_running_job_ids_on_slurm(self, mocker):
        mocker.patch("os.getlogin", return_value="alice")
        squeue_output = (
            b"  JOBID PARTITION     NAME     USER\n"
            b"  12345      main   job1   alice\n"
            b"  67890      main   job2   alice\n"
        )
        mocker.patch(
            "chemsmart.utils.cluster.subprocess.Popen",
            side_effect=[
                FakeCompletedProcess(b""),
                FakeCompletedProcess(squeue_output),
            ],
        )
        helper = ClusterHelper()
        job_ids = helper._get_running_job_ids_on_slurm()
        assert job_ids == [12345, 67890]

    def test_get_running_job_ids_on_slurm_parses_array_ids(self, mocker):
        """Array IDs use the numeric parent before the underscore."""
        mocker.patch("os.getlogin", return_value="alice")
        squeue_output = (
            b"  JOBID PARTITION     NAME     USER\n"
            b"  1001       main   water_sp alice\n"
            b"  123_[1-4]  main   mols_opt_batch_array alice\n"
            b"  456_1      main   mols_sp_batch_array alice\n"
        )
        mocker.patch(
            "chemsmart.utils.cluster.subprocess.Popen",
            side_effect=[
                FakeCompletedProcess(b""),
                FakeCompletedProcess(squeue_output),
            ],
        )
        helper = ClusterHelper()
        job_ids = helper._get_running_job_ids_on_slurm()
        assert job_ids == [1001, 123, 456]

    def test_get_running_job_ids_on_slurm_no_matches(self, mocker):
        mocker.patch("os.getlogin", return_value="alice")
        mocker.patch(
            "chemsmart.utils.cluster.subprocess.Popen",
            side_effect=[
                FakeCompletedProcess(b""),
                FakeCompletedProcess(b""),
            ],
        )
        helper = ClusterHelper()
        assert helper._get_running_job_ids_on_slurm() == []

    @pytest.mark.parametrize(
        "job_name",
        ["gaussian_mymol", "orca_mymol", "chemsmart_sub_mymol.sh"],
    )
    def test_get_running_job_names_on_slurm(self, mocker, job_name):
        mocker.patch("os.getlogin", return_value="alice")
        squeue_output = b"  12345      main   job1   alice\n"
        sacct_output = (
            b"User       JobID       JobName\n"
            + f"alice      12345       {job_name}\n".encode()
            + b"alice      99999       completed_job\n"
            + b"bob        12345       another_users_job\n"
        )

        popen_returns = [
            FakeCompletedProcess(b""),
            FakeCompletedProcess(squeue_output),
            FakeCompletedProcess(sacct_output),
        ]
        mocker.patch(
            "chemsmart.utils.cluster.subprocess.Popen",
            side_effect=popen_returns,
        )
        helper = ClusterHelper()
        names = helper._get_running_job_names_on_slurm()
        assert names == [job_name]

    # Running array tasks are listed one per line (123_1, 123_2); queued
    # ones share a single line (123_[4-6]). sacct uses the same IDs.
    ARRAY_SQUEUE = (
        b"  123_1      main   mols_opt_batch_array alice\n"
        b"  123_2      main   mols_opt_batch_array alice\n"
        b"  123_[4-6]  main   mols_opt_batch_array alice\n"
    )
    ARRAY_SACCT = (
        b"User       JobID       JobName\n"
        b"alice      123_1       mols_opt_batch_array\n"
        b"alice      123_2       mols_opt_batch_array\n"
        b"alice      123_[4-6]   mols_opt_batch_array\n"
        b"alice      99999       completed_job\n"
    )

    def test_get_running_job_names_on_slurm_parses_array_ids(self, mocker):
        """int("123_1") is 1231, so array names never matched squeue."""
        mocker.patch("os.getlogin", return_value="alice")
        mocker.patch(
            "chemsmart.utils.cluster.subprocess.Popen",
            side_effect=[
                FakeCompletedProcess(b""),
                FakeCompletedProcess(self.ARRAY_SQUEUE),
                FakeCompletedProcess(self.ARRAY_SACCT),
            ],
        )
        helper = ClusterHelper()
        names = helper._get_running_job_names_on_slurm()
        assert names == ["mols_opt_batch_array"] * 3

    def test_slurm_array_jobs_are_not_looked_up_on_torque(self, mocker):
        """A queued 123_[4-6] row used to send the lookup to PBS."""
        mocker.patch("os.getlogin", return_value="alice")
        mocker.patch(
            "chemsmart.utils.cluster.subprocess.Popen",
            side_effect=[
                FakeCompletedProcess(b""),
                FakeCompletedProcess(self.ARRAY_SQUEUE),
                FakeCompletedProcess(b""),
                FakeCompletedProcess(self.ARRAY_SQUEUE),
                FakeCompletedProcess(self.ARRAY_SACCT),
            ],
        )
        helper = ClusterHelper()
        torque = mocker.patch.object(helper, "_get_running_jobs_on_torque")
        job_ids, job_names = helper.get_running_jobs()
        torque.assert_not_called()
        assert set(job_ids) == {123}
        assert set(job_names) == {"mols_opt_batch_array"}

    def test_get_running_jobs_slurm_success(self, mocker):
        mocker.patch("os.getlogin", return_value="alice")
        helper = ClusterHelper()
        mocker.patch.object(
            helper,
            "_get_running_job_ids_on_slurm",
            return_value=[1, 2],
        )
        mocker.patch.object(
            helper,
            "_get_running_job_names_on_slurm",
            return_value=["a", "b"],
        )
        ids, names = helper.get_running_jobs()
        assert ids == [1, 2]
        assert names == ["a", "b"]

    def test_get_running_jobs_falls_back_to_torque(self, mocker):
        mocker.patch("os.getlogin", return_value="alice")
        helper = ClusterHelper()
        mocker.patch.object(
            helper,
            "_get_running_job_ids_on_slurm",
            side_effect=RuntimeError("no slurm"),
        )
        mocker.patch.object(
            helper,
            "_get_running_jobs_on_torque",
            return_value=([3], ["c"]),
        )
        ids, names = helper.get_running_jobs()
        assert ids == [3]
        assert names == ["c"]

    def test_get_running_jobs_no_scheduler_available(self, mocker):
        mocker.patch("os.getlogin", return_value="alice")
        helper = ClusterHelper()
        mocker.patch.object(
            helper,
            "_get_running_job_ids_on_slurm",
            side_effect=RuntimeError("no slurm"),
        )
        mocker.patch.object(
            helper,
            "_get_running_jobs_on_torque",
            side_effect=FileNotFoundError(),
        )
        ids, names = helper.get_running_jobs()
        assert ids == []
        assert names == []

    def test_names_query_failure_discards_partial_slurm_result(self, mocker):
        """Fallback IDs and names must come from the same scheduler."""
        mocker.patch("os.getlogin", return_value="alice")
        helper = ClusterHelper()
        mocker.patch.object(
            helper, "_get_running_job_ids_on_slurm", return_value=[1]
        )
        mocker.patch.object(
            helper,
            "_get_running_job_names_on_slurm",
            side_effect=RuntimeError("accounting unavailable"),
        )
        torque = mocker.patch.object(
            helper,
            "_get_running_jobs_on_torque",
            return_value=([2], ["orca_molecule"]),
        )

        assert helper.get_running_jobs() == ([2], ["orca_molecule"])
        torque.assert_called_once_with()


class TestClusterHelperTorque:
    """Tests for PBS/Torque job discovery."""

    @pytest.mark.parametrize(
        "job_name", ["gaussian_mymol", "orca_mymol", "custom_job.sh"]
    )
    def test_get_running_jobs_on_torque(self, mocker, job_name):
        mocker.patch("os.getlogin", return_value="alice")
        qstat_output = (
            b"Job Id: 555.server\n"
            b"    Job_Owner = alice@server\n"
            + f"    Job_Name = {job_name}\n".encode()
        )
        mocker.patch(
            "chemsmart.utils.cluster.subprocess.Popen",
            side_effect=[
                FakeCompletedProcess(b""),
                FakeCompletedProcess(qstat_output),
            ],
        )
        helper = ClusterHelper()
        job_ids, job_names = helper._get_running_jobs_on_torque()
        assert job_ids == [555]
        assert job_names == [job_name]

    def test_get_running_jobs_on_torque_no_duplicate_ids(self, mocker):
        mocker.patch("os.getlogin", return_value="alice")
        qstat_output = (
            b"Job Id: 555.server\n"
            b"Job Id: 555.server\n"
            b"    Job_Name = chemsmart_sub_mymol.sh\n"
        )
        mocker.patch(
            "chemsmart.utils.cluster.subprocess.Popen",
            side_effect=[
                FakeCompletedProcess(b""),
                FakeCompletedProcess(qstat_output),
            ],
        )
        helper = ClusterHelper()
        job_ids, _ = helper._get_running_jobs_on_torque()
        assert job_ids == [555]

    def test_get_running_jobs_on_torque_parses_array_ids(self, mocker):
        """Array IDs use the numeric parent before the brackets."""
        mocker.patch("os.getlogin", return_value="alice")
        qstat_output = (
            b"Job Id: 1001.server\n"
            b"    Job_Name = water_sp\n"
            b"Job Id: 123[].server\n"
            b"    Job_Name = mols_opt_batch_array\n"
            b"Job Id: 456[1].server.example.org\n"
            b"    Job_Name = mols_sp_batch_array\n"
            b"Job Id: 456[2].server.example.org\n"
            b"    Job_Name = mols_sp_batch_array\n"
        )
        mocker.patch(
            "chemsmart.utils.cluster.subprocess.Popen",
            side_effect=[
                FakeCompletedProcess(b""),
                FakeCompletedProcess(qstat_output),
            ],
        )
        helper = ClusterHelper()
        job_ids, job_names = helper._get_running_jobs_on_torque()
        assert job_ids == [1001, 123, 456]
        assert "mols_opt_batch_array" in job_names


class TestPubchemNetworkAvailability:
    """Tests for is_pubchem_network_available."""

    def test_returns_true_when_connection_succeeds(self, mocker):
        mocker.patch(
            "chemsmart.utils.cluster.socket.create_connection",
            return_value=None,
        )
        assert is_pubchem_network_available() is True

    def test_returns_false_on_os_error(self, mocker):
        mocker.patch(
            "chemsmart.utils.cluster.socket.create_connection",
            side_effect=OSError(),
        )
        assert is_pubchem_network_available() is False


class TestPubchemApiAvailability:
    """Tests for is_pubchem_api_available."""

    @pytest.mark.parametrize("status_code", [200, 404])
    def test_returns_true_for_success_and_not_found(self, mocker, status_code):
        mock_response = mocker.Mock(status_code=status_code)
        mocker.patch(
            "chemsmart.utils.cluster.requests.get",
            return_value=mock_response,
        )
        assert is_pubchem_api_available() is True

    @pytest.mark.parametrize("status_code", [500, 503])
    def test_returns_false_for_server_errors(self, mocker, status_code):
        mock_response = mocker.Mock(status_code=status_code)
        mocker.patch(
            "chemsmart.utils.cluster.requests.get",
            return_value=mock_response,
        )
        assert is_pubchem_api_available() is False

    def test_returns_false_on_request_exception(self, mocker):
        mocker.patch(
            "chemsmart.utils.cluster.requests.get",
            side_effect=requests.exceptions.Timeout(),
        )
        assert is_pubchem_api_available() is False

    def test_returns_false_on_os_error(self, mocker):
        mocker.patch(
            "chemsmart.utils.cluster.requests.get",
            side_effect=OSError(),
        )
        assert is_pubchem_api_available() is False

from pathlib import Path

import pytest

from onca.config import data_dir, data_dir_warnings, location_warnings


def test_env_override(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    assert data_dir() == tmp_path


def test_default_is_home(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("ONCA_DATA_DIR", raising=False)
    assert data_dir() == Path.home() / "onca-data"


def test_warns_about_cloud_synced_locations() -> None:
    assert data_dir_warnings(Path("/mnt/c/Users/Harry/OneDrive/data"))
    assert data_dir_warnings(Path("/home/harry/onca-data")) == []


def make_fake_repo(root: Path) -> Path:
    root.mkdir(parents=True)
    (root / "pyproject.toml").write_text('[project]\nname = "onca"\n')
    return root


def test_location_warnings_flag_the_onca_repository(tmp_path: Path) -> None:
    repo = make_fake_repo(tmp_path / "onca")
    warnings = location_warnings(repo / "results" / "run1")  # need not exist yet
    assert len(warnings) == 1
    assert "inside the Onca source repository" in warnings[0]


def test_location_warnings_ignore_other_projects(tmp_path: Path) -> None:
    other = tmp_path / "other"
    other.mkdir()
    (other / "pyproject.toml").write_text('[project]\nname = "something-else"\n')
    assert location_warnings(other / "out") == []
    assert location_warnings(tmp_path / "plain") == []


def test_location_warnings_flag_cloud_folders() -> None:
    warnings = location_warnings(Path("/home/harry/Dropbox/results"))
    assert len(warnings) == 1
    assert "cloud-synced" in warnings[0]


def test_real_repository_is_detected() -> None:
    repo = Path(__file__).parents[1]
    assert any("inside the Onca source repository" in w for w in location_warnings(repo / "x"))


def test_cloud_warning_for_relative_paths_and_links(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ING-09: working inside OneDrive with `--out results` gave no warning.
    synced = tmp_path / "OneDrive" / "work"
    synced.mkdir(parents=True)
    monkeypatch.chdir(synced)
    assert "cloud-synced" in location_warnings(Path("results"))[0]
    link = tmp_path / "plain"
    link.symlink_to(synced)
    assert "cloud-synced" in location_warnings(link / "out")[0]


@pytest.mark.parametrize(
    "path",
    [
        "/mnt/g/My Drive/onca",
        "/mnt/g/Shared drives/lab/onca",
        "/Users/h/Library/CloudStorage/GoogleDrive-h@example.org/onca",
        "/Users/h/Library/Mobile Documents/com~apple~CloudDocs/onca",
    ],
)
def test_other_sync_folders_are_flagged_once(path: str) -> None:
    warnings = location_warnings(Path(path))
    assert len(warnings) == 1 and "cloud-synced" in warnings[0]


def test_folder_names_that_only_resemble_a_sync_folder_are_not_flagged() -> None:
    assert location_warnings(Path("/data/my drive tests/onca")) == []

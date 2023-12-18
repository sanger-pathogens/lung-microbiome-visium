import os
import pytest

from visualization import insert_character_for_colour


@pytest.mark.parametrize(
    "test_isatty, expected",
    [
        (True, "\x1b[32mA\x1b[0m\x1b[31mT\x1b[0mGC"),
        (False, "ATGC"),
    ],
)
def test_insert_character_for_colour(
    monkeypatch: pytest.MonkeyPatch, test_isatty: bool, expected: str
) -> None:
    # Arrange
    monkeypatch.setattr(os, "isatty", lambda fd: test_isatty)
    monkeypatch.setattr("sys.stdout.isatty", lambda: test_isatty)
    monkeypatch.setattr("sys.stdout.fileno", lambda: 1)

    # Act
    kmer = "ATGC"
    position_list = [0, 1]
    red_zone = (1, 2)
    output = insert_character_for_colour(kmer, position_list, red_zone)

    # Assert
    assert output == expected

import pytest

from visium_prototype import *


def test_validate_red_zone():
    assert validate_red_zone(None, None, 5) == (0, 5)
    assert validate_red_zone(2, 4, 5) == (1, 4)
    with pytest.raises(AssertionError):
        validate_red_zone(2, 4, 3)
    with pytest.raises(AssertionError):
        validate_red_zone(4, 2, 5)

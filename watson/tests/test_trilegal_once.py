import types
from unittest.mock import patch

from watson.watson import Watson


def _fetch(target):
    return Watson._Watson__fetch_trilegal_once(target)


def test_the_population_is_downloaded_once_and_kept_in_the_target():
    target = types.SimpleNamespace(trilegal_fname=None, trilegal_url="http://trilegal/result", ID=7)
    with patch("watson.watson.trilegal_funcs.save_trilegal", return_value="7_TRILEGAL.csv") as save:
        _fetch(target)
    save.assert_called_once_with("http://trilegal/result", 7)
    assert target.trilegal_fname == "7_TRILEGAL.csv"


def test_a_target_that_already_has_its_population_does_not_ask_again():
    target = types.SimpleNamespace(trilegal_fname="mine.csv", trilegal_url=None, ID=7)
    with patch("watson.watson.trilegal_funcs.save_trilegal") as save:
        _fetch(target)
    save.assert_not_called()
    assert target.trilegal_fname == "mine.csv"


def test_if_the_download_fails_the_scenarios_ask_for_it_themselves():
    target = types.SimpleNamespace(trilegal_fname=None, trilegal_url="http://trilegal/result", ID=7)
    with patch("watson.watson.trilegal_funcs.save_trilegal", side_effect=RuntimeError("down")):
        _fetch(target)
    assert target.trilegal_fname is None

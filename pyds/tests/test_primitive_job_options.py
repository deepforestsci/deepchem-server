"""Tests that Primitive injects compute_type / capacity_type into JSON payloads."""

import json

import responses

from pyds import Featurize
from pyds.settings import Settings


URL = "http://localhost:8000/primitive/featurize"


def _body(test_settings: Settings, **kw) -> dict:
    with responses.RequestsMock() as rsps:
        rsps.add(responses.POST, URL, json={"ok": True})
        Featurize(settings=test_settings, **kw)._post("/primitive/featurize", json={"a": 1})
        return json.loads(rsps.calls[0].request.body or "{}")


def test_not_set_leaves_payload(test_settings: Settings) -> None:
    assert _body(test_settings) == {"a": 1}


def test_options_injected(test_settings: Settings) -> None:
    assert _body(test_settings, compute_type="gpu", capacity_type="dedicated") == {
        "a": 1,
        "compute_type": "gpu",
        "capacity_type": "dedicated"
    }


def test_caller_keys_not_overwritten(test_settings: Settings) -> None:
    with responses.RequestsMock() as rsps:
        rsps.add(responses.POST, URL, json={"ok": True})
        Featurize(settings=test_settings, compute_type="gpu")._post(URL.replace("http://localhost:8000", ""),
                                                                    json={"compute_type": "cpu"})
        assert json.loads(rsps.calls[0].request.body or "{}") == {"compute_type": "cpu"}

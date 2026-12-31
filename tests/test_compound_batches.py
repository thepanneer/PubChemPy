from types import SimpleNamespace

import pytest

import pubchempy


@pytest.fixture
def calls(monkeypatch):
    calls = []
    responses = {
        "C": [297],
        "O": [962],
        "methane": [297],
        "water": [962],
        "C,O": [297, 962],
        "1,2": [1, 2],
    }

    def get_json(identifier, namespace, searchtype=None, **kwargs):
        calls.append((identifier, namespace, searchtype, kwargs))
        key = (
            ",".join(str(x) for x in identifier)
            if isinstance(identifier, (list, tuple))
            else identifier
        )
        if key not in responses:
            return None
        return {"PC_Compounds": [{"cid": cid} for cid in responses[key]]}

    monkeypatch.setattr(pubchempy, "get_json", get_json)
    monkeypatch.setattr(pubchempy, "Compound", lambda r: SimpleNamespace(**r))
    return calls


@pytest.mark.parametrize("namespace", ["smiles", "inchi", "sdf"])
@pytest.mark.parametrize("container", [list, tuple])
def test_single_value_namespaces_query_each_identifier(calls, namespace, container):
    result = pubchempy.get_compounds(container(["C", "O"]), namespace, record_type="2d")
    assert [c.cid for c in result] == [297, 962]
    assert calls == [
        ("C", namespace, None, {"record_type": "2d"}),
        ("O", namespace, None, {"record_type": "2d"}),
    ]


def test_names_skip_missing_compounds_and_duplicates(calls):
    result = pubchempy.get_compounds(
        ["methane", "unknown compound", "water", "methane"], "name"
    )
    assert [c.cid for c in result] == [297, 962]


def test_single_identifier_and_cid_list_remain_single_requests(calls):
    assert [c.cid for c in pubchempy.get_compounds("C", "smiles")] == [297]
    assert [c.cid for c in pubchempy.get_compounds([1, 2])] == [1, 2]
    assert len(calls) == 2


def test_empty_list_preserves_validation_error():
    with pytest.raises(ValueError, match="identifier/cid cannot be None"):
        pubchempy.get_compounds([], "smiles")

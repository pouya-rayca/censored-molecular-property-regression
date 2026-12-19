from censoredqsar.audit import audit


def test_resamples_accounted_for():
    data = {
        "smiles": ["C", "CC", "CCC"],
        "bounds": [[1, 1], [2, 2], [None, 3]],
        "replicates": 10,
    }
    a = audit(data, {})
    assert a == audit(data, {})
    assert a["successful"] + a["discarded"] == 10
    assert a["discarded"] > 0

import ephetron


def test_version() -> None:
    assert isinstance(ephetron.__version__, str)
    assert ephetron.__version__

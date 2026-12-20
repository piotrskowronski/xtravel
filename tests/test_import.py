def test_import():
    import xtravel
    assert xtravel._pkg_root.is_dir()

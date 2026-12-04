import wavy.wconfig


def test_load_default():
    c = wavy.wconfig.load_or_default("model_cfg.yaml")

    assert isinstance(c, dict)
    print(c)

    assert c["ARCMFC3"]["vardef"]["Hs"] == "VHM0"


def test_set_config_file_override(tmp_path):
    import yaml

    p = tmp_path / "custom_model_cfg.yaml"
    p.write_text(yaml.safe_dump({"custom": {"foo": "bar"}}), encoding="utf-8")
    try:
        wavy.wconfig.set_config_file("model_cfg.yaml", str(p))
        cfg = wavy.wconfig.load_or_default("model_cfg.yaml")
        assert cfg == {"custom": {"foo": "bar"}}
    finally:
        wavy.wconfig.clear_config_overrides()

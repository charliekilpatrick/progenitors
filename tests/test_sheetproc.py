"""Unit tests for sheetproc module."""
import os
import pytest

# Allow tests to run without real credentials
if "PROGENITORS_SHEET" not in os.environ:
    os.environ.setdefault("PROGENITORS_SHEET", "test-dummy")
if "YSE_USER" not in os.environ:
    os.environ.setdefault("YSE_USER", "test")
if "YSE_PASSWORD" not in os.environ:
    os.environ.setdefault("YSE_PASSWORD", "test")


def test_transpose():
    from progenitors.sheets.sheetproc import transpose
    data = [[1, 2, 3], [4, 5, 6]]
    out = transpose(data)
    assert out == [[1, 4], [2, 5], [3, 6]]


def test_params_cols():
    from progenitors.sheets.sheetproc import params
    assert "cols" in params
    assert "Name" in params["cols"]
    assert "SHEET" in params


def test_convert_table_to_lists():
    from astropy.table import Table
    from progenitors.sheets.sheetproc import convert_table_to_lists, params
    t = Table({"Name": ["SN1", "SN2"], "RA": ["01:00:00", "02:00:00"], "Dec": ["+00:00", "+01:00"]})
    out = convert_table_to_lists(t)
    assert out[0] == list(params["cols"])  # header row
    assert len(out) == 3  # header + 2 rows
    assert "SN1" in str(out[1])


def test_load_save_metadata_roundtrip(tmp_path):
    from astropy.table import Table
    from progenitors.sheets.sheetproc import (
        METADATA_FILE_SUFFIX,
        load_metadata_from_file,
        save_metadata_to_file,
    )

    all_data = {"Type Ia": Table({"Name": ["SN1"], "RA": ["00:00"], "Dec": ["+00"]})}
    all_data["Type Ia"].meta = {"SN1": {"test": 1}}
    save_metadata_to_file(all_data, str(tmp_path))
    zst = tmp_path / f"Type_Ia{METADATA_FILE_SUFFIX}"
    assert zst.is_file(), f"expected {zst}"
    loaded = {"Type Ia": Table({"Name": ["SN1"], "RA": ["00:00"], "Dec": ["+00"]})}
    loaded = load_metadata_from_file(loaded, str(tmp_path))
    assert loaded["Type Ia"].meta.get("SN1", {}).get("test") == 1


def test_slim_object_tables_roundtrip_and_distance_hydrate():
    from astropy.table import Table, MaskedColumn
    import numpy as np
    from progenitors.sheets.sheetproc import (
        ensure_astropy_table,
        meta_has_fat_object_tables,
        meta_needs_slim_rewrite,
        slim_object_tables_in_meta,
        table_to_slim_columns,
    )

    dist = Table(
        {
            "(m-M)": [30.0, 31.0],
            "err(m-M)": MaskedColumn([0.1, np.nan], mask=[False, True]),
            "D(Mpc)": [10.0, 12.0],
            "Method": ["Cepheids", "TF"],
            "REFCODE": ["2010ApJ...717..603V", "2011ApJ...1.1A"],
            "Notes": ["a", "b"],
        }
    )
    meta = {
        "SN1": {
            "distance": {"table": dist},
            "ned": {"name": "NGC1", "redshift_data": Table({"z": [0.01]})},
            "osc": {"photometry": Table({"time": [1.0], "band": ["V"], "magnitude": [12.0], "e_magnitude": [0.1]})},
        }
    }
    assert meta_has_fat_object_tables(meta)
    assert meta_needs_slim_rewrite(meta)
    assert slim_object_tables_in_meta(meta) == 1
    assert not meta_has_fat_object_tables(meta)
    assert "redshift_data" not in meta["SN1"]["ned"]
    slim = meta["SN1"]["distance"]["table"]
    assert slim["_fmt"] == "cols"
    assert slim["columns"]["Method"] == ["Cepheids", "TF"]
    assert slim["columns"]["err(m-M)"][1] is None

    hydrated = ensure_astropy_table(slim)
    assert len(hydrated) == 2
    assert list(hydrated["Method"]) == ["Cepheids", "TF"]
    # Masked numeric columns must support comparisons used by get_best_distance.
    assert list((hydrated["err(m-M)"] > 0).filled(False)) == [True, False]
    # Round-trip encode again is stable.
    again = table_to_slim_columns(hydrated)
    assert again["columns"]["REFCODE"][0].startswith("2010")


def test_load_metadata_recover_from_backup_when_main_corrupt(tmp_path, monkeypatch):
    """Corrupt primary .pkl.zst should fall back to backup/*.backup.pkl.zst."""
    from astropy.table import Table

    from progenitors.sheets.sheetproc import (
        METADATA_BACKUP_SUFFIX,
        METADATA_FILE_SUFFIX,
        load_metadata_from_file,
        _atomic_metadata_zstd_dump,
    )

    monkeypatch.setenv("PROGENITORS_METADATA_QUARANTINE_CORRUPT", "1")
    savekey = "Type_Ia"
    backup_dir = tmp_path / "backup"
    backup_dir.mkdir()
    main = tmp_path / f"{savekey}{METADATA_FILE_SUFFIX}"
    backup = backup_dir / f"{savekey}{METADATA_BACKUP_SUFFIX}"
    meta_good = {"SN1": {"recovered": True}}
    _atomic_metadata_zstd_dump(meta_good, str(backup))
    main.write_bytes(b"\x00\x01\x02not-zstd")

    all_data = {"Type Ia": Table({"Name": ["SN1"], "RA": ["00:00"], "Dec": ["+00"]})}
    loaded = load_metadata_from_file(all_data, str(tmp_path))
    assert loaded["Type Ia"].meta["SN1"]["recovered"] is True
    assert (tmp_path / f"{savekey}{METADATA_FILE_SUFFIX}.corrupt").is_file()


def test_load_metadata_legacy_pkl(tmp_path):
    """Uncompressed .pkl is still readable until migrated by a save."""
    import pickle

    from astropy.table import Table
    from progenitors.sheets.sheetproc import (
        LEGACY_METADATA_SUFFIX,
        METADATA_FILE_SUFFIX,
        load_metadata_from_file,
        save_metadata_to_file,
    )

    pkl = tmp_path / f"Type_Ia{LEGACY_METADATA_SUFFIX}"
    with open(pkl, "wb") as f:
        pickle.dump({"SN9": {"legacy": True}}, f)

    loaded = {"Type Ia": Table({"Name": ["SN9"], "RA": ["00:00"], "Dec": ["+00"]})}
    loaded = load_metadata_from_file(loaded, str(tmp_path))
    assert loaded["Type Ia"].meta["SN9"]["legacy"] is True

    save_metadata_to_file(loaded, str(tmp_path))
    assert (tmp_path / f"Type_Ia{METADATA_FILE_SUFFIX}").is_file()
    assert not pkl.is_file()


def test_load_save_metadata_parallel_sheets(tmp_path):
    """Multiple sheet keys round-trip (exercises threaded load/save paths)."""
    from astropy.table import Table
    from progenitors.sheets.sheetproc import load_metadata_from_file, save_metadata_to_file

    all_data = {
        "Type Ia": Table({"Name": ["A"], "RA": ["00:00"], "Dec": ["+00"]}),
        "Type II": Table({"Name": ["B"], "RA": ["01:00"], "Dec": ["+01"]}),
    }
    all_data["Type Ia"].meta = {"A": {"n": 1}}
    all_data["Type II"].meta = {"B": {"n": 2}}
    save_metadata_to_file(all_data, str(tmp_path))

    loaded = {
        "Type Ia": Table({"Name": ["A"], "RA": ["00:00"], "Dec": ["+00"]}),
        "Type II": Table({"Name": ["B"], "RA": ["01:00"], "Dec": ["+01"]}),
    }
    loaded = load_metadata_from_file(loaded, str(tmp_path))
    assert loaded["Type Ia"].meta["A"]["n"] == 1
    assert loaded["Type II"].meta["B"]["n"] == 2


def test_atomic_pickle_dump_keeps_existing_on_failure(tmp_path, monkeypatch):
    """Failed serialize must not truncate an existing target file."""
    import pickle

    from progenitors.sheets import sheetproc as sp

    path = tmp_path / "existing.pkl"
    path.write_bytes(b"KEEP_ME")

    def _fail_dump(*_args, **_kwargs):
        raise RuntimeError("simulated write failure")

    monkeypatch.setattr(pickle, "dump", _fail_dump)
    with pytest.raises(RuntimeError):
        sp._atomic_pickle_dump({"x": 1}, str(path))
    assert path.read_bytes() == b"KEEP_ME"


def test_download_progenitor_data_reads_public_csv(monkeypatch):
    """Downloads keep real tab titles and do not send Google credentials."""
    from progenitors.sheets.sheetproc import download_progenitor_data

    html = """
    items.push({name: "Type Ib\\/c", pageUrl: "https://example/sheet?gid=5", gid: "5",initialSheet: ("5" == gid)});
    items.push({name: "Type Ia", pageUrl: "https://example/sheet?gid=9", gid: "9",initialSheet: ("9" == gid)});
    """
    csv_ibc = "Name,Discovery Date,Redshift\nSN1,2020-01-02,1\n,2020-01-03,0.5\nSN2,2021-05-06,\n"
    csv_ia = "Column 1,Column 2,Column 3\n"

    class _Response:
        def __init__(self, text, content_type, status_code=200, url=""):
            self.text = text
            self.content = text.encode()
            self.headers = {"Content-Type": content_type}
            self.status_code = status_code
            self.url = url

        def raise_for_status(self):
            if self.status_code >= 400:
                import requests
                raise requests.HTTPError(
                    f"{self.status_code} for url: {self.url}", response=self
                )

    def fake_get(url, timeout=60, headers=None):
        assert "sheet-id" in url
        assert headers and headers.get("User-Agent")
        if url.endswith("/htmlview"):
            assert timeout == 60
            return _Response(html, "text/html")
        assert "format=csv" in url
        assert timeout == 180
        if "gid=5" in url:
            return _Response(csv_ibc, "text/csv; charset=utf-8")
        if "gid=9" in url:
            return _Response(csv_ia, "text/csv; charset=utf-8")
        raise AssertionError(url)

    monkeypatch.setattr("progenitors.sheets.sheetproc.requests.get", fake_get)
    data = download_progenitor_data("sheet-id")
    assert list(data["Type Ib/c"]["Name"]) == ["SN1", "SN2"]
    assert list(data["Type Ib/c"]["Discovery Date"]) == ["2020-01-02", "2021-05-06"]
    assert list(data["Type Ib/c"]["Redshift"]) == ["1", ""]
    assert data["Type Ib/c"].meta["name"] == "Type Ib/c"
    assert len(data["Type Ia"]) == 0
    assert "Name" in data["Type Ia"].colnames
    assert "Classification" in data["Type Ia"].colnames


def test_download_progenitor_data_retries_export_400(monkeypatch):
    from progenitors.sheets.sheetproc import download_progenitor_data

    html = 'items.push({name: "Type Ia", pageUrl: "https://example/sheet?gid=9", gid: "9"});'
    calls = {"csv": 0}

    class _Response:
        def __init__(self, text, content_type, status_code, url):
            self.text = text
            self.content = text.encode()
            self.headers = {"Content-Type": content_type}
            self.status_code = status_code
            self.url = url

        def raise_for_status(self):
            if self.status_code >= 400:
                import requests
                raise requests.HTTPError(str(self.status_code), response=self)

    def fake_get(url, timeout=60, headers=None):
        if url.endswith("/htmlview"):
            return _Response(html, "text/html", 200, url)
        calls["csv"] += 1
        if calls["csv"] == 1:
            return _Response("Bad Request", "text/html", 400, "https://doc.googleusercontent.com/export/*/sheet")
        return _Response("Name,Classification\nSN2026a,SN Ia\n", "text/csv", 200, url)

    monkeypatch.setattr("progenitors.sheets.sheetproc.requests.get", fake_get)
    monkeypatch.setattr("progenitors.sheets.sheetproc.time.sleep", lambda _delay: None)
    data = download_progenitor_data("sheet-id")
    assert calls["csv"] == 2
    assert list(data["Type Ia"]["Name"]) == ["SN2026a"]


def test_download_falls_back_to_sheets_api(monkeypatch, tmp_path):
    import requests

    from progenitors.sheets import sheetproc

    key = tmp_path / "service-account.json"
    key.write_text("{}")
    monkeypatch.setenv("PROGENITORS_SERVICE_ACCOUNT_JSON", str(key))

    def _fail(*_args, **_kwargs):
        raise requests.HTTPError("400 Client Error")

    monkeypatch.setattr(sheetproc, "_public_get", _fail)

    def _read(request_fn, **_kwargs):
        return request_fn()

    class _Values:
        def get(self, spreadsheetId, range, valueRenderOption):
            assert range == "'Type Ia'"
            return type("Req", (), {"execute": lambda self: {
                "values": [["Name", "Classification"], ["SN2026a", "SN Ia"]]
            }})()

    class _Spreadsheets:
        def get(self, spreadsheetId):
            assert spreadsheetId == "sheet-id"
            return type("Req", (), {"execute": lambda self: {
                "sheets": [{"properties": {"title": "Type Ia"}}]
            }})()

        def values(self):
            return _Values()

    monkeypatch.setattr(sheetproc, "_sheets_api", lambda: _Spreadsheets())
    monkeypatch.setattr(sheetproc, "_execute_sheets_read", _read)
    data = sheetproc.download_progenitor_data("sheet-id")
    assert list(data["Type Ia"]["Name"]) == ["SN2026a"]


def test_download_progenitor_data_rejects_unlisted_sheet(monkeypatch):
    from progenitors.sheets.sheetproc import download_progenitor_data

    monkeypatch.delenv("PROGENITORS_SERVICE_ACCOUNT_JSON", raising=False)

    class _Response:
        text = "<html>login</html>"
        content = b"<html>login</html>"
        headers = {"Content-Type": "text/html"}
        status_code = 200
        url = "https://docs.google.com/spreadsheets/d/sheet-id/htmlview"

        def raise_for_status(self):
            return None

    monkeypatch.setattr(
        "progenitors.sheets.sheetproc.requests.get",
        lambda *args, **kwargs: _Response(),
    )
    with pytest.raises(RuntimeError, match="list spreadsheet tabs"):
        download_progenitor_data("sheet-id")


def test_sheets_api_rejects_oauth_client_secret(tmp_path, monkeypatch):
    from progenitors.sheets.sheetproc import _sheets_api

    key = tmp_path / "client_secret.json"
    key.write_text('{"web": {"client_id": "x", "client_secret": "y"}}')
    monkeypatch.setenv("PROGENITORS_SERVICE_ACCOUNT_JSON", str(key))
    with pytest.raises(ValueError, match="OAuth client secret"):
        _sheets_api()


def test_sheets_api_requires_service_account_file(monkeypatch):
    from progenitors.sheets.sheetproc import _sheets_api

    monkeypatch.delenv("PROGENITORS_SERVICE_ACCOUNT_JSON", raising=False)
    with pytest.raises(FileNotFoundError, match="PROGENITORS_SERVICE_ACCOUNT_JSON"):
        _sheets_api()


def test_detach_imaging_merges_existing_sidecar(tmp_path):
    from astropy.table import Table

    from progenitors.sheets.sheetproc import (
        detach_imaging_from_meta,
        imaging_path,
        load_object_imaging,
        _decompress_metadata_blob,
    )

    hst = Table(
        rows=[("ACS/WFC", 10.0, 20.0, 1200.0, "F555W", 58000.12)],
        names=("instrument_name", "ra", "dec", "exptime", "filter", "start_time"),
    )
    roman = Table(
        rows=[("WFI", 10.0, 20.0, 41.1, "F158", 60000.5)],
        names=("instrument_name", "ra", "dec", "exptime", "filter", "start_time"),
    )
    meta = {
        "all_sndata": Table({
            "Name": ["SN2026a"],
            "Discovery Date": ["2026-01-01"],
        }),
        "SN2026a": {"hst": {"data": hst}},
    }
    detach_imaging_from_meta(meta, str(tmp_path))
    meta["SN2026a"]["roman"] = {"data": roman}
    detach_imaging_from_meta(meta, str(tmp_path))
    with open(imaging_path(str(tmp_path), "SN2026a"), "rb") as handle:
        imaging = _decompress_metadata_blob(handle.read())
    assert set(imaging) == {"hst", "roman"}
    assert len(imaging["hst"]["data"]) == 1
    assert meta["SN2026a"]["hst"]["preexplosion_seconds"] == 1200.0
    load_object_imaging(meta, "SN2026a", str(tmp_path))
    assert len(meta["SN2026a"]["hst"]["data"]) == 1


def test_detach_imaging_uses_live_table_discovery_when_all_sndata_stale(tmp_path):
    """New ingest rows exist on the live table before all_sndata is refreshed."""
    from astropy.table import Table

    from progenitors.sheets.sheetproc import detach_imaging_from_meta

    hst = Table(
        rows=[("ACS/WFC", 10.0, 20.0, 900.0, "F555W", 58000.12)],
        names=("instrument_name", "ra", "dec", "exptime", "filter", "start_time"),
    )
    live = Table({
        "Name": ["2026tn300"],
        "Discovery Date": ["2026-12-18 12:00:00"],
    })
    meta = {
        # Stale snapshot from before the dummy was ingested.
        "all_sndata": Table({"Name": ["old"], "Discovery Date": ["2020-01-01"]}),
        "2026tn300": {"hst": {"data": hst}},
    }
    detach_imaging_from_meta(meta, str(tmp_path), table=live)
    assert meta["2026tn300"]["hst"]["preexplosion_seconds"] == 900.0
    assert "data" not in meta["2026tn300"]["hst"]


def test_pre_post_seconds_count_each_exposure_once():
    """Raw frames of one product all carry the full product exposure time."""
    from astropy.table import Table

    from progenitors.sheets.sheetproc import mission_pre_post_seconds

    data = Table(
        rows=[
            ("WFC3/UVIS", 1085.0, "F814W", 56711.31075351),
            ("WFC3/UVIS", 1085.0, "F814W", 56711.31075352),
            ("WFC3/UVIS", 1098.0, "F475W", 56711.32825352),
            ("WFC3/UVIS", 1098.0, "F475W", 56711.32825352),
            ("ACS/WFC", 696.0, "F606W", 61500.0),
        ],
        names=("instrument_name", "exptime", "filter", "start_time"),
    )
    assert mission_pre_post_seconds(data, 61000.0) == (2183.0, 696.0)


def test_detach_without_discovery_date_is_not_refetched(tmp_path):
    from astropy.table import Table

    from progenitors.sheets.sheetproc import detach_imaging_from_meta

    frames = Table({"instrument_name": ["ACS/WFC"], "filter": ["F814W"],
                    "start_time": [59000.0], "exptime": [500.0]})
    table = Table({"Name": ["PS24cut"], "Discovery Date": [""]}, dtype=["U20", "U30"])
    meta = {"PS24cut": {"hst": {"data": frames}}}
    detach_imaging_from_meta(meta, str(tmp_path), table=table)
    # Neither empty (which means "fetch again") nor a false zero.
    assert meta["PS24cut"]["hst"] == {"in_sidecar": True}

    table["Discovery Date"][0] = "2024-01-01 00:00:00"
    detach_imaging_from_meta(meta, str(tmp_path), table=table)
    assert meta["PS24cut"]["hst"] == {"preexplosion_seconds": 500.0, "postexplosion_seconds": 0.0}

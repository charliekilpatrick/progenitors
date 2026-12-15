"""Unit tests for util module (root)."""
import copy
import io
import os
import zipfile

import numpy as np
import pytest
from astropy.table import Table

# Set minimal env so util can be imported (it reads PROGENITORS_SHEET, etc.)
for key in ("PROGENITORS_SHEET", "PROGENITORS_SHEET_TEST", "TNS_API_KEY", "TNS_BOT_NAME",
            "TNS_BOT_ID", "YSE_USER", "YSE_PASSWORD", "ADS_AUTHCODE", "GMAIL_LOGIN",
            "GMAIL_PASSWORD", "MY_EMAIL"):
    os.environ.setdefault(key, "test-dummy")


def test_is_number():
    from progenitors.util import is_number
    assert is_number(1.0) is True
    assert is_number("1.5") is True
    assert is_number(0) is True
    assert is_number("abc") is False
    assert is_number(None) is False
    assert is_number(np.nan) is False


def test_check_dict():
    from progenitors.util import check_dict
    d = {"a": {"b": {"c": 1}}}
    assert check_dict(d, ["a", "b", "c"]) == 1
    assert check_dict(d, ["a", "b"]) == {"c": 1}
    assert check_dict(d, ["a", "x"]) is None
    assert check_dict(d, ["z"]) is None
    assert check_dict(None, ["a"]) is None


def test_round_to_n():
    from progenitors.util import round_to_n
    assert round_to_n(123.456, 2) == "123.46"
    assert round_to_n(0.00123, 2).replace(" ", "") == "0.00"


def test_parse_coord_deg():
    from progenitors.util import parse_coord
    coord = parse_coord(10.5, 20.0)
    assert coord is not None
    assert abs(coord.ra.deg - 10.5) < 0.01
    assert abs(coord.dec.deg - 20.0) < 0.01


def test_parse_coord_sexagesimal():
    from progenitors.util import parse_coord
    coord = parse_coord("00:00:00", "+00:00:00")
    assert coord is not None
    assert abs(coord.ra.deg) < 0.01
    assert abs(coord.dec.deg) < 0.01


def test_parse_coord_array():
    from progenitors.util import parse_coord
    ra = [10.0, 20.0]
    dec = [5.0, 10.0]
    coords = parse_coord(ra, dec)
    assert coords is not None
    assert len(coords) == 2


def test_format_date():
    from progenitors.util import format_date
    out = format_date("2020-01-15 12:30:00")
    assert "2020" in out
    assert "01" in out
    assert "15" in out


def test_get_tns_header():
    from progenitors.util import get_tns_header
    # Just check it returns a dict with User-Agent
    h = get_tns_header()
    assert isinstance(h, dict)
    assert "User-Agent" in h
    assert "tns_marker" in h["User-Agent"]


def test_get_coord_from_row():
    from progenitors.util import get_coord
    row = Table({"RA": ["01:36:48.161"], "Dec": ["+15:45:31.00"]})
    coord = get_coord(row[0])
    assert coord is not None


def test_get_coord_dict_row():
    from progenitors.util import get_coord
    class DictRow:
        def keys(self):
            return ["RA", "Dec"]
        def __getitem__(self, k):
            return "01:36:48.161" if k == "RA" else "+15:45:31.00"
    coord = get_coord(DictRow())
    assert coord is not None


def test_get_classification_mask_minimal_table():
    from progenitors.util import get_classification_mask
    t = Table({
        "Classification": ["SN II"],
        "Name": ["SN2020test"],
        "Discovery Date": ["2020-01-01"],
        "Redshift": [""],
    })
    t.meta = {}
    mask = get_classification_mask(t)
    assert mask is not None
    assert len(mask) == 1
    assert mask.dtype == bool


def _sample_tns_public_objects_zip_bytes():
    csv = (
        "2025-03-24 00:00:00\n"
        "objid,name_prefix,name,ra,declination\n"
        "1,SN,SN2025a,10.0,20.0\n"
    )
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        zf.writestr("tns_public_objects.csv", csv.encode("utf-8"))
    return buf.getvalue()


def test_parse_tns_public_objects_zip_bytes():
    from progenitors.util import parse_tns_public_objects_zip_bytes

    t = parse_tns_public_objects_zip_bytes(_sample_tns_public_objects_zip_bytes())
    assert len(t) == 1
    assert "name" in t.colnames
    assert t["name"][0] == "SN2025a"
    assert t["objid"][0] == 1


def test_parse_tns_public_objects_zip_bytes_no_csv_member():
    from progenitors.util import parse_tns_public_objects_zip_bytes

    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        zf.writestr("readme.txt", b"x")
    with pytest.raises(ValueError, match="No .csv"):
        parse_tns_public_objects_zip_bytes(buf.getvalue())


def test_fetch_tns_public_objects_zip_bytes_requires_api_key():
    import progenitors.util as u
    from progenitors.util import fetch_tns_public_objects_zip_bytes

    saved = copy.deepcopy(u.params["tns"])
    try:
        u.params["tns"] = {"api_key": "", "bot_id": "1", "bot_name": "bot"}
        with pytest.raises(ValueError, match="TNS_API_KEY"):
            fetch_tns_public_objects_zip_bytes()
    finally:
        u.params["tns"] = saved


def test_fetch_tns_public_objects_zip_bytes_requires_bot_marker_fields():
    import progenitors.util as u
    from progenitors.util import fetch_tns_public_objects_zip_bytes

    saved = copy.deepcopy(u.params["tns"])
    try:
        u.params["tns"] = {"api_key": "k", "bot_id": "", "bot_name": "bot"}
        with pytest.raises(ValueError, match="TNS_BOT_ID"):
            fetch_tns_public_objects_zip_bytes()
    finally:
        u.params["tns"] = saved


def test_normalize_spectral_classification():
    from progenitors.util import normalize_spectral_classification

    assert normalize_spectral_classification("") == ""
    assert normalize_spectral_classification("Ia") == "SN Ia"
    assert normalize_spectral_classification("II P") == "SN II-P"


def test_apply_tns_public_catalog_to_sndata_name_only():
    from astropy.table import Table

    from progenitors.util import apply_tns_public_catalog_to_sndata

    tns = Table(
        rows=[
            ("SN 2024AA", "Ia", ""),
            ("AT 2024BB", "II P", "AT2024BB, SN 2024BB"),
        ],
        names=("name", "type", "internal_names"),
    )
    sheet = Table(
        {
            "Name": ["2024AA", "2024BB", "nomatch"],
            "RA": ["01:00:00", "12:00:00.0", "00:00:01"],
            "Dec": ["+10:00:00", "+00:00:00", "+89:00:00"],
            "Classification": ["Candidate", "Candidate", "Candidate"],
        }
    )
    sheet.meta = {}
    sndata = {"Type Ia": sheet}
    apply_tns_public_catalog_to_sndata(sndata, tns)

    assert sheet["Classification"][0] == "SN Ia"
    assert sheet["Classification"][1] == "SN II-P"
    assert sheet["Classification"][2] == "Candidate"
    assert sheet.meta["2024AA"]["tns"]["object_type"]["name"] == "Ia"


def test_apply_tns_public_catalog_fills_blank_redshift_only():
    from astropy.table import Table

    from progenitors.util import apply_tns_public_catalog_to_sndata

    tns = Table(
        rows=[
            ("SN 2024vjm", "SN Iax[02cx-like]", "", 0.0028),
            ("SN 2024keep", "Ia", "", 0.01),
        ],
        names=("name", "type", "internal_names", "redshift"),
    )
    sheet = Table(
        {
            "Name": ["2024vjm", "2024keep"],
            "Classification": ["Candidate", "SN Ia"],
            "Redshift": ["", "0.050000"],
            "Distance": ["", "200 (10)"],
            "Distance Method": ["", "Surface Brightness Fluctuations"],
            "Ref. (Distance)": ["", "https://example.test/keep"],
        }
    )
    sheet.meta = {}
    apply_tns_public_catalog_to_sndata({"Type Ia": sheet}, tns)

    assert sheet["Classification"][0] == "SN Iax"
    assert float(sheet["Redshift"][0]) == pytest.approx(0.0028)
    assert float(sheet["Redshift"][1]) == pytest.approx(0.05)
    assert float(str(sheet["Distance"][0]).split()[0]) == pytest.approx(12.42, abs=0.2)
    assert sheet["Distance Method"][0] == "Redshift"
    assert sheet["Distance"][1] == "200 (10)"
    assert sheet["Distance Method"][1] == "Surface Brightness Fluctuations"
    assert float(sheet.meta["2024vjm"]["tns"]["redshift"]) == pytest.approx(0.0028)


def test_prepare_tns_public_crossmatch_missing_column():
    from astropy.table import Table

    from progenitors.util import prepare_tns_public_crossmatch

    bad = Table({"name": ["a"]})
    with pytest.raises(ValueError, match="missing"):
        prepare_tns_public_crossmatch(bad)


def test_gather_type_and_place_unbinned_stack_rows():
    from progenitors.util import gather_type, place_unbinned_rows

    def _sheet(rows):
        table = Table(
            rows=rows,
            names=("Name", "Classification", "Discovery Date"),
        )
        table.meta = {name: {"src": name} for name, _cls, _date in rows}
        return table

    sndata = {
        "Type Ia": _sheet([("SN1", "SN Ia", "2020-01-01"), ("SN2", "SN II", "2020-02-01")]),
        "Other": _sheet([("SN3", "AGN", "2019-01-01"), ("SN4", "mystery", "2019-06-01")]),
    }
    new_sndata = {
        "Type Ia": gather_type(sndata, "Type Ia"),
        "Other": gather_type(sndata, "Other"),
    }
    assert list(new_sndata["Type Ia"]["Name"]) == ["SN1"]
    assert new_sndata["Type Ia"].meta["SN1"]["src"] == "SN1"
    # "mystery" matches no bin, so it is not in Other until the leftover pass.
    assert list(new_sndata["Other"]["Name"]) == ["SN3"]
    place_unbinned_rows(sndata, new_sndata)
    assert list(new_sndata["Other"]["Name"]) == ["SN3", "SN2", "SN4"]
    assert new_sndata["Other"].meta["SN4"]["src"] == "SN4"


def test_alert_ledger_bootstrap_does_not_mail(tmp_path, monkeypatch):
    from astropy.table import Table

    from progenitors import pipeline
    from progenitors.util import load_alert_ledger

    table = Table(
        rows=[("SN1998Y", "SN Ia"), ("SN2026zzz", "SN Ia")],
        names=("Name", "Classification"),
    )
    table.meta["mask"] = [False, False]
    monkeypatch.setitem(pipeline.util.params, "metadata", str(tmp_path))
    sent = []
    monkeypatch.setattr(pipeline.util, "post_alert", lambda row: sent.append(row["Name"]) or True)

    pipeline._send_new_volume_alerts({"Type Ia": table, "Other": table})
    assert sent == []
    assert load_alert_ledger(str(tmp_path)) == {"SN1998Y", "SN2026zzz"}

    pipeline._send_new_volume_alerts({"Type Ia": table})
    assert sent == []


def test_alert_ledger_sends_only_new_names(tmp_path, monkeypatch):
    from astropy.table import Table

    from progenitors import pipeline
    from progenitors.util import load_alert_ledger, save_alert_ledger

    save_alert_ledger(str(tmp_path), ["SN1998Y"])
    table = Table(
        rows=[("SN1998Y", "SN Ia"), ("SN2026zzz", "SN Ia")],
        names=("Name", "Classification"),
    )
    table.meta["mask"] = [False, True]
    extra = Table(rows=[("SN2026zzz", "SN Ia")], names=("Name", "Classification"))
    extra.meta["mask"] = [False]
    monkeypatch.setitem(pipeline.util.params, "metadata", str(tmp_path))
    sent = []

    def _send(row):
        sent.append(str(row["Name"]))
        return str(row["Name"]) != "SN-fail"

    monkeypatch.setattr(pipeline.util, "post_alert", _send)
    pipeline._send_new_volume_alerts({"Type Ia": table, "Type IIn": extra})
    assert sent == ["SN2026zzz"]
    assert load_alert_ledger(str(tmp_path)) == {"SN1998Y", "SN2026zzz"}


def test_alert_ledger_keeps_failed_send_for_retry(tmp_path, monkeypatch):
    from astropy.table import Table

    from progenitors import pipeline
    from progenitors.util import load_alert_ledger, save_alert_ledger

    save_alert_ledger(str(tmp_path), [])
    table = Table(rows=[("SN2026zzz", "SN Ia")], names=("Name", "Classification"))
    table.meta["mask"] = [False]
    monkeypatch.setitem(pipeline.util.params, "metadata", str(tmp_path))
    monkeypatch.setattr(pipeline.util, "post_alert", lambda row: False)
    pipeline._send_new_volume_alerts({"Type Ia": table})
    assert load_alert_ledger(str(tmp_path)) == set()


def test_get_yse_targets_ignores_login_html(monkeypatch):
    from progenitors.util import get_yse_targets

    class _Response:
        status_code = 200
        text = "<!DOCTYPE html><html><title>Log in</title></html>"

        def raise_for_status(self):
            return None

    monkeypatch.setattr(
        "progenitors.util.requests.get",
        lambda *args, **kwargs: _Response(),
    )
    assert get_yse_targets("160") is None


def _imaging_table():
    from astropy.table import Table

    hst = Table(
        rows=[("ACS/WFC", 10.0, 20.0, 1200.0, "F555W", 58000.12)],
        names=("instrument_name", "ra", "dec", "exptime", "filter", "start_time"),
    )
    jwst = Table(
        rows=[
            ("NIRCAM/IMAGE", 10.0, 20.0, 359.0, "F200W", 60201.214),
            ("NIRCAM/IMAGE", 10.0, 20.0, 100.0, "F444W", 62000.0),
        ],
        names=("instrument_name", "ra", "dec", "exptime", "filter", "start_time"),
    )
    roman = Table(
        rows=[("WFI", 10.0, 20.0, 41.1, "F158", 60000.5)],
        names=("instrument_name", "ra", "dec", "exptime", "filter", "start_time"),
    )
    euclid = Table(
        rows=[
            ("VIS", 10.0, 20.0, 560.52, "VIS", 60545.666),
            ("NISP", 10.0, 20.0, 87.2, "NIR_H", 60545.70),
        ],
        names=("instrument_name", "ra", "dec", "exptime", "filter", "start_time"),
    )
    return hst, jwst, roman, euclid


def test_preexplosion_summary_lists_hst_jwst_roman_and_euclid():
    from astropy.table import Table

    from progenitors.util import preexplosion_imaging_lines, preexplosion_seconds

    hst, jwst, roman, euclid = _imaging_table()
    table = Table({
        "Name": ["SN2026a"],
        "Discovery Date": ["2026-01-01"],
    })
    table.meta["SN2026a"] = {
        "hst": {"data": hst},
        "jwst": {"data": jwst},
        "roman": {"data": roman},
        "euclid": {"data": euclid},
    }
    lines = preexplosion_imaging_lines(table[0])
    assert lines == [
        "HST ACS/WFC 58000.12 F555W 1200.0",
        "Roman WFI 60000.50 F158 41.1",
        "JWST NIRCam 60201.21 F200W 359.0",
        "Euclid VIS 60545.67 VIS 560.5",
        "Euclid NIR 60545.70 NIR_H 87.2",
    ]
    assert preexplosion_seconds(table[0], table, "euclid") == pytest.approx(560.52 + 87.2)
    assert preexplosion_seconds(table[0], table, "roman") == pytest.approx(41.1)


def test_preexplosion_summary_caps_a_long_list():
    from astropy.table import Table

    from progenitors.util import preexplosion_imaging_lines

    rows = [("VIS", 10.0, 20.0, 100.0, "VIS", 50000.0 + 2 * i) for i in range(40)]
    euclid = Table(
        rows=rows,
        names=("instrument_name", "ra", "dec", "exptime", "filter", "start_time"),
    )
    table = Table({"Name": ["SN2026a"], "Discovery Date": ["2026-01-01"]})
    table.meta["SN2026a"] = {"euclid": {"data": euclid}}
    lines = preexplosion_imaging_lines(table[0])
    assert len(lines) == 31
    assert lines[-1] == "... and 10 more pre-explosion exposures"
    assert lines[0].startswith("Euclid VIS 50000.00")


def test_classification_mask_accepts_euclid_without_hst():
    from astropy.table import Table

    from progenitors.util import get_classification_mask

    _, _, _, euclid = _imaging_table()
    none = euclid[:0]
    table = Table({
        "Name": ["SN2026a", "SN2026b"],
        "Classification": ["SN Ia", "SN Ia"],
        "Discovery Date": ["2026-01-01", "2026-01-01"],
        "Redshift": ["0.01", "0.01"],
    })
    table.meta["SN2026a"] = {"ned": {"redshift": "0.01"}, "euclid": {"data": euclid}}
    table.meta["SN2026b"] = {"ned": {"redshift": "0.01"}, "euclid": {"data": none}}
    mask = get_classification_mask(table)
    assert list(mask) == [False, True]


def test_classification_mask_accepts_jwst_or_roman_without_hst():
    from astropy.table import Table

    from progenitors.util import get_classification_mask

    _, jwst, roman, _ = _imaging_table()
    none = jwst[:0]
    table = Table({
        "Name": ["SN2026j", "SN2026r", "SN2026z"],
        "Classification": ["SN Ia", "SN Ia", "SN Ia"],
        "Discovery Date": ["2026-01-01", "2026-01-01", "2026-01-01"],
        "Redshift": ["0.01", "0.01", "0.01"],
    })
    table.meta["SN2026j"] = {"ned": {"redshift": "0.01"}, "jwst": {"data": jwst}}
    table.meta["SN2026r"] = {"ned": {"redshift": "0.01"}, "roman": {"data": roman}}
    table.meta["SN2026z"] = {"ned": {"redshift": "0.01"}, "jwst": {"data": none}}
    mask = get_classification_mask(table)
    assert list(mask) == [False, False, True]


def test_classification_mask_keeps_row_redshift_without_ned():
    from astropy.table import Table

    from progenitors.util import get_classification_mask, get_redshift

    _, _, _, euclid = _imaging_table()
    table = Table({
        "Name": ["2024vjm", "nedhost"],
        "Classification": ["SN Iax", "SN Ia"],
        "Discovery Date": ["2024-09-13", "2026-01-01"],
        "Redshift": ["0.002800", "0.050000"],
    })
    table.meta["2024vjm"] = {"euclid": {"data": euclid}, "ned": {"error": "timeout data"}}
    table.meta["nedhost"] = {"ned": {"redshift": "0.010000"}, "euclid": {"data": euclid}}
    assert get_redshift(table[0], table) == "0.002800"
    # Sheet / TNS transient z outranks a conflicting NED host z.
    assert get_redshift(table[1], table) == "0.050000"
    mask = get_classification_mask(table)
    # The second row's sheet redshift is 0.05, so the distance cut excludes it.
    assert bool(mask[0]) is False
    assert bool(mask[1]) is True


def test_host_redshift_veto_and_glade_angular_ceiling():
    from progenitors.util import (
        _glade_max_sep_deg,
        _host_redshift_consistent,
    )

    assert _host_redshift_consistent(2.56, 0.000011) is False
    assert _host_redshift_consistent(0.001, 0.000011) is True
    assert _host_redshift_consistent(None, 0.000011) is True
    # LMC distance → size-scaled angle is huge, but global cap is 1°.
    assert _glade_max_sep_deg(0.04997) == 1.0
    # At 100 Mpc, 50 kpc subtends ~0.029°.
    assert 0.02 < _glade_max_sep_deg(100.0) < 0.04


def test_local_group_footprint_gating_and_stale_lmc(monkeypatch):
    from astropy.table import Table

    from progenitors import util

    # 2022ret-like: far from LMC, high z, cached LMC host must be stale.
    row_far = {
        "Name": "2022ret",
        "RA": "00:14:25.115",
        "Dec": "-30:23:32.86",
        "Redshift": "2.560000",
    }
    table_far = Table({
        "Name": ["2022ret"],
        "RA": ["00:14:25.115"],
        "Dec": ["-30:23:32.86"],
        "Redshift": ["2.560000"],
    })
    table_far.meta["2022ret"] = {
        "ned": {
            "name": "LMC",
            "ra": 80.85,
            "DEC": -69.76,
            "redshift": 0.000011,
            "distance": 0.04997,
            "separation": 49.95,
        },
        "tns": {"redshift": "2.560000"},
    }
    assert util._stale_local_group_ned(table_far[0], table_far, table_far.meta["2022ret"]["ned"])

    # Inside LMC footprint with consistent low z → not stale; LG row is appended.
    table_near = Table({
        "Name": ["SN_LMC"],
        "RA": ["05:23:34"],
        "Dec": ["-69:45:00"],
        "Redshift": ["0.0005"],
    })
    coord = util.get_coord(table_near[0])
    empty = util._glade_empty_table()
    filled = util._append_local_group_hosts(empty, coord)
    assert "LMC" in list(filled["GWGC"])
    assert "SMC" not in list(filled["GWGC"])  # still outside SMC footprint

    # Empty GLADE + far from LG → still no candidates after cuts.
    class _Empty:
        def __len__(self):
            return 0

    monkeypatch.setattr(util.Vizier, "query_region", lambda *a, **k: _Empty())
    out = util.check_glade(table_far[0], table=table_far)
    assert out.get("error") == "no candidates"
    assert out.get("name") is None

    # In-footprint LMC SN with empty GLADE associates to LMC.
    table_near.meta["SN_LMC"] = {"tns": {"redshift": "0.0005"}}
    out_near = util.check_glade(table_near[0], table=table_near)
    assert out_near.get("name") == "LMC"
    assert out_near.get("error") is None


def test_get_redshift_prefers_tns_over_conflicting_ned():
    from astropy.table import Table

    from progenitors.util import get_redshift

    table = Table({
        "Name": ["2022ret"],
        "Redshift": [""],
    })
    table.meta["2022ret"] = {
        "ned": {"name": "LMC", "redshift": 0.000011},
        "tns": {"redshift": "2.560000"},
    }
    assert get_redshift(table[0], table) == "2.560000"


def test_add_yse_targets_uses_tns_public_catalog():
    from astropy.table import Table

    from progenitors.util import add_yse_targets

    sndata = {
        "Type Ia": Table({
            "Name": ["AlreadyHere"],
            "RA": ["01:00:00.000"],
            "Dec": ["+00:00:00.000"],
            "Redshift": ["0.01"],
            "Discovery Date": ["2020-01-01 00:00:00"],
            "Classification": ["SN Ia"],
        }),
        "Type II-P/II-L": Table({
            "Name": Table.Column([], dtype="U64"),
            "RA": Table.Column([], dtype="U32"),
            "Dec": Table.Column([], dtype="U32"),
            "Redshift": Table.Column([], dtype="U32"),
            "Discovery Date": Table.Column([], dtype="U32"),
            "Classification": Table.Column([], dtype="U32"),
        }),
        "Other": Table({
            "Name": Table.Column([], dtype="U64"),
            "RA": Table.Column([], dtype="U32"),
            "Dec": Table.Column([], dtype="U32"),
            "Redshift": Table.Column([], dtype="U32"),
            "Discovery Date": Table.Column([], dtype="U32"),
            "Classification": Table.Column([], dtype="U32"),
        }),
    }
    tns = Table({
        "name": ["AlreadyHere", "2026newt", "2026bare", "2026far", "2026agn"],
        "ra": [15.0, 30.0, 45.0, 60.0, 75.0],
        "declination": [-10.0, 20.0, 5.0, 1.0, -2.0],
        "discoverydate": [
            "2020-01-01 00:00:00",
            "2026-06-01 12:00:00",
            "2026-07-01 12:00:00",
            "2026-08-01 12:00:00",
            "2026-09-01 12:00:00",
        ],
        "redshift": [0.01, 0.015, 0.01, 0.05, 0.01],
        "type": ["SN Ia", "SN II", "", "SN Ia", "AGN"],
    })
    out = add_yse_targets(sndata, tns_table=tns)
    assert list(out["Type Ia"]["Name"]) == ["AlreadyHere"]
    assert list(out["Type II-P/II-L"]["Name"]) == ["2026newt"]
    assert list(out["Type II-P/II-L"]["Classification"]) == ["SN II"]
    assert len(out["Other"]) == 0  # blank type / non-SN / high-z skipped


def test_post_alert_includes_preexplosion_summary(monkeypatch):
    from astropy.table import Table

    from progenitors import util

    hst, jwst, roman, euclid = _imaging_table()
    table = Table({
        "Name": ["SN2026a"],
        "RA": ["19:09:25.780"],
        "Dec": ["-63:50:01.748"],
        "Classification": ["SN Ia"],
        "Host": ["NGC 1"],
        "Redshift": ["0.01"],
        "Distance": ["40"],
        "Discovery Date": ["2026-01-01"],
        "YSEPZ": [""],
        "TNS": [""],
    })
    table.meta["SN2026a"] = {
        "hst": {"data": hst},
        "jwst": {"data": jwst},
        "roman": {"data": roman},
        "euclid": {"data": euclid},
    }
    captured = {}

    def _send(*args, **kwargs):
        captured["body"] = args[3]
        return True

    monkeypatch.setattr(util, "sendEmail", _send)
    assert util.post_alert(table[0]) is True
    assert "19:09:25.780 -63:50:01.748" in captured["body"]
    assert "https://www.wis-tns.org/object/SN2026a" in captured["body"]
    assert "mast.stsci.edu" in captured["body"]
    assert "287.357417" in captured["body"]
    assert "-63.833819" in captured["body"]
    assert "sky.esa.int/esasky" in captured["body"]
    assert "Euclid%20DR1%20Colour%20Wide" in captured["body"]
    assert "Euclid NIR 60545.70 NIR_H 87.2" in captured["body"]
    assert "JWST NIRCam 60201.21 F200W 359.0" in captured["body"]
    assert "Roman WFI 60000.50 F158 41.1" in captured["body"]
    assert "F444W" not in captured["body"]


def test_tns_link_is_present_when_the_api_reply_is_empty():
    from astropy.table import Table

    from progenitors.util import get_tns

    table = Table({"Name": ["2024vjm"]})
    table.meta["2024vjm"] = {"tns": {"error": "bad dict"}}
    assert get_tns(table[0], table) == "https://www.wis-tns.org/object/2024vjm"


def test_euclid_products_collapse_duplicate_frames(monkeypatch):
    from astropy.table import Table

    from progenitors.util import get_euclid_data

    frames = Table(
        rows=[
            ("VIS", "VIS", "IMAGE", "SCIENCE", 60545.666, 560.52, 10.0, 20.0),
            ("VIS", "VIS", "IMAGE", "SCIENCE", 60545.666, 560.52, 10.0, 20.0),
            ("VIS", "", "IMAGE", "SCIENCE", 60219.56, 560.5, 10.0, 20.0),
            ("NISP", "Y", "IMAGE", "SCIENCE", 60219.57, 87.2, 10.0, 20.0),
            ("NISP", "NIR_Y", "SPECTROSCOPY", "SCIENCE", 60545.80, 90.0, 10.0, 20.0),
            ("VIS", "", "IMAGE", "CALIB", 60219.65, 2.0, 10.0, 20.0),
            ("VIS", "", "IMAGE", "CALIB", 60219.66, 0.0, 10.0, 20.0),
        ],
        names=(
            "instrument_name", "filter_name", "technique", "category",
            "start_time_mjd", "duration", "ra", "dec",
        ),
    )
    monkeypatch.setattr("progenitors.util._query_euclid_frames", lambda *args: frames)
    row = {
        "Name": "SN2026a",
        "RA": "17:51:07.2",
        "Dec": "+65:31:50.8",
    }
    out = get_euclid_data(row)
    data = out["data"]
    assert len(data) == 3
    assert list(data["filter"]) == ["VIS", "VIS", "NIR_Y"]


def test_roman_products_keep_science_and_collapse_detectors(monkeypatch):
    from astropy.table import Table

    from progenitors.util import get_roman_data

    frames = Table(
        rows=[
            ("WFI_IMAGE", "detector", "F158", 41.1, 10.0, 20.0, "2026-01-01T00:00:00"),
            ("WFI_IMAGE", "detector", "F158", 41.1, 10.0, 20.0, "2026-01-01T00:00:00"),
            ("WFI_IMAGE", "detector", "F062", 50.0, 10.0, 20.0, "2026-01-01T01:00:00"),
            ("WFI_IM_DARK", "detector", "DARK", 177.0, 10.0, 20.0, "2026-01-01T02:00:00"),
            ("WFI_IMAGE", "skycell", "F158", 41.1, 10.0, 20.0, "2026-01-01T03:00:00"),
            ("WFI_FLAT", "detector", "F158", 10.0, 10.0, 20.0, "2026-01-01T04:00:00"),
        ],
        names=(
            "exposure_type", "dataset_category", "optical_element",
            "exposure_time", "ra", "dec", "exposure_start_time",
        ),
    )
    monkeypatch.setattr("progenitors.util._query_roman_frames", lambda *args: frames)
    row = {
        "Name": "SN2026a",
        "RA": "10:00:00",
        "Dec": "+02:00:00",
    }
    out = get_roman_data(row)
    data = out["data"]
    assert len(data) == 2
    assert list(data["filter"]) == ["F158", "F062"]
    assert list(data["instrument_name"]) == ["WFI", "WFI"]


def test_euclid_query_keeps_science_frames_on_the_supernova():
    from progenitors.util import _euclid_frame_query

    query = _euclid_frame_query(
        "dr1.raw_frame", "obs_time_mjd", "exposure_time", 8.53708333, -30.76793889, 1.0 / 3600.0
    )
    assert "category = 'SCIENCE'" in query
    assert "exposure_time > 0" in query
    assert "CIRCLE(8.53708333, -30.76793889, 0.00027778)" in query


def test_euclid_visit_sums_same_filter_exposures():
    from astropy.table import Table

    from progenitors.util import preexplosion_imaging_lines

    euclid = Table(
        rows=[
            ("VIS", 10.0, 20.0, 560.5, "VIS", 60294.60),
            ("VIS", 10.0, 20.0, 89.5, "VIS", 60294.61),
            ("VIS", 10.0, 20.0, 560.5, "VIS", 60294.79),
            ("NISP", 10.0, 20.0, 87.2, "NIR_H", 60294.62),
            ("VIS", 10.0, 20.0, 560.5, "VIS", 60310.00),
        ],
        names=("instrument_name", "ra", "dec", "exptime", "filter", "start_time"),
    )
    table = Table({"Name": ["2024abbv"], "Discovery Date": ["2024-11-13"]})
    table.meta["2024abbv"] = {"euclid": {"data": euclid}}
    assert preexplosion_imaging_lines(table[0]) == [
        "Euclid VIS 60294.60 VIS 1210.5",
        "Euclid NIR 60294.62 NIR_H 87.2",
        "Euclid VIS 60310.00 VIS 560.5",
    ]


@pytest.mark.remote
def test_fetch_tns_public_objects_table_live():
    """Download real TNS archive when credentials are set (not dummy test values)."""
    key = (os.environ.get("TNS_API_KEY") or "").strip()
    bot = (os.environ.get("TNS_BOT_NAME") or "").strip()
    bid = (os.environ.get("TNS_BOT_ID") or "").strip()
    if not key or not bot or not bid:
        pytest.skip("TNS_API_KEY, TNS_BOT_NAME, TNS_BOT_ID not all set")
    if key == "test-dummy" or bot == "test-dummy":
        pytest.skip("TNS env vars are placeholder test-dummy values")

    from progenitors.util import fetch_tns_public_objects_table

    t = fetch_tns_public_objects_table(timeout=600)
    cols = {c.lower() for c in t.colnames}
    assert "name" in cols
    assert "objid" in cols
    assert len(t) > 1000

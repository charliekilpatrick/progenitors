"""
Distance-method hierarchy, host-association cuts, and email alert settings.

Used by: progenitors.util
Location: progenitors/settings/util.py
"""
# Distance method preference order: name -> list of keys to match in NED/refs
DM_HIERARCHY = [
    {"name": "Cepheids", "keys": ["Cepheids", "Cepheid"]},
    {"name": "TRGB", "keys": ["TRGB"]},
    {"name": "Tully-Fisher", "keys": ["Tully-Fisher", "Tully est"]},
    {"name": "Fundamental Plane", "keys": ["FP"]},
    {"name": "SNIa", "keys": ["SNIa"]},
    {"name": "SNII", "keys": ["SNII optical", "SNII radio"]},
    {"name": "Sosies", "keys": ["Sosies"]},
    {"name": "Planetary Nebula Luminosity Function", "keys": ["PNLF"]},
    {"name": "Ring Diameter", "keys": ["Ring Diameter"]},
]

# Local Group / Magellanic Clouds: only considered when the transient falls
# inside footprint_deg of the galaxy center (never injected into every GLADE
# search). Distances in Mpc; BMAG used by the GLADE luminosity ranking.
LOCAL_GROUP_HOSTS = [
    {
        "name": "LMC",
        "ra": 80.85,
        "dec": -69.76,
        "z": 0.000011,
        "dist_mpc": 0.04997,
        "bmag": -17.75,
        "footprint_deg": 8.0,
    },
    {
        "name": "SMC",
        "ra": 13.1867,
        "dec": -72.8286,
        "z": 0.000175,
        "dist_mpc": 0.0621,
        "bmag": -16.8,
        "footprint_deg": 3.0,
    },
    {
        "name": "M31",
        "ra": 10.6847929,
        "dec": 41.2690650,
        "z": -0.001001,
        "dist_mpc": 0.731,
        "bmag": -20.10,
        "footprint_deg": 2.0,
    },
    {
        "name": "M33",
        "ra": 23.4620417,
        "dec": 30.6602222,
        "z": -0.000597,
        "dist_mpc": 0.832,
        "bmag": -18.31,
        "footprint_deg": 1.5,
    },
]

# GLADE host association: projected kpc cut plus an angular ceiling. The
# angular limit is min(GLADE_MAX_SEP_DEG, R_assoc/D) so nearby galaxies cannot
# pass a large-angle θ×D "projected kpc" cut.
GLADE_MAX_SEP_KPC = 50.0
GLADE_ASSOC_RADIUS_KPC = 50.0
GLADE_MAX_SEP_DEG = 1.0
# Full catalog, cached under <metadata>/glade. VizieR is used only without it.
GLADE_CATALOG_URL = "https://glade.elte.hu/GLADE_2.4.txt"

# Reject a host when |z_sn - z_gal| exceeds max(MIN_DZ, FRAC*|z_sn|).
HOST_REDSHIFT_VETO_MIN_DZ = 0.005
HOST_REDSHIFT_VETO_FRAC = 0.15

# TNS public-catalog ingest triage (add_yse_targets). Keep the cold merge small:
# only spectroscopically classified SNe below this redshift are added to sheets.
# Later we can drop the SN-type requirement and alert when nearby ATs classify.
TNS_INGEST_MAX_REDSHIFT = 0.02
TNS_INGEST_REQUIRE_SUPERNOVA_TYPE = True

# Email alert (from-addr label, SMTP, subject); to/login/password come from env
EMAIL_FROM_ADDR = "Supernova Progenitor Alerts"
EMAIL_SMTP_SERVER = "smtp.gmail.com"
EMAIL_SMTP_PORT = 587
EMAIL_SUBJECT = "Supernova Progenitor Target Summary"
EMAIL_MSG_TEMPLATE = """<html><body><p>Bright transients for APF follow up</p>
{targets}
<p>CDK</p>
</body></html>"""

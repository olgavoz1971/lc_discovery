"""Coverage of the mission as published in the VO Registry (stored once).

Record: ivo://org.gavo.dc/gaia/q2/ssa
Asked: http://reg.g-vo.org/tap (RegTAP), 2026-12-22.
Written by tools/fetch_registry_coverage.py; do not edit by hand. Time limits are
rounded outward to whole MJD days; spectral limits are as published (joules).
"""

REGISTRY_SPATIAL_MOC = (
    "0/0-11"
)

REGISTRY_TEMPORAL = ((57174.0, 57174.0),)

REGISTRY_SPECTRAL = ((1.9860000339105558e-19, 4.966000003965298e-19),)

"""Coverage of the mission as published in the VO Registry (stored once).

Record: ivo://org.gavo.dc/bgds/l2/ssa
Asked: http://reg.g-vo.org/tap (RegTAP), 2026-12-19.
Written by tools/fetch_registry_coverage.py; do not edit by hand. Time limits are
rounded outward to whole MJD days; spectral limits are as published (joules).
"""

REGISTRY_SPATIAL_MOC = (
    "3/336 338 450-451 461 472 591-592 613 615 621 651-652 659 662-663 4/1301 1303 1358 "
    "1376-1377 1379-1380 1382 1794 1816 1818-1819 1822-1823 1829 1840-1841 1892 1894 "
    "1897 2327 2333 2335 2357-2359 2376 2378 2400 2402 2408 2492-2493 2495 2528 2530 "
    "2536 2538 2591 2599 2601-2603 2612-2614 2616 2634-2635 2643 2646-2647 2656-2657 "
    "2688-2690"
)

REGISTRY_TEMPORAL = ((55439.0, 58752.0),)

REGISTRY_SPECTRAL = ((1.777000056698933e-19, 6.621000226094551e-19),)

"""Inspect day 345 C-1H crossflow in an OPM Flow restart without Modal."""

import math


def shutdown_c1h(rst, report):
    h = rst["INTEHEAD"]
    if (rst["SEQNUM"], rst["DOUBHEAD"][0], report["TIME"], h[11]) != (
        (28,),
        345,
        345,
        44431,
    ):
        raise ValueError("Expected the day 345 Norne restart")
    # OPM output/eclipse/VectorItems, zero-based offsets. Completion rows
    # are padded to NCWMAX even for wells with fewer perforations.
    nwells, ncwmax = h[16:18]
    niwel, _, nxwel, nzwel = h[24:28]
    nicon, nscon, nxcon = h[32:35]
    count, status, depth, water, pressure = 4, 5, 1, 1, 34
    if niwel <= count or nxwel <= water or nzwel < 1:
        raise ValueError("Unexpected OPM well layout")
    if nicon <= status or nscon <= depth or nxcon <= pressure:
        raise ValueError("Unexpected OPM completion layout")

    (w,) = [i for i in range(nwells) if rst["ZWEL"][i * nzwel] == "C-1H"]
    n = rst["IWEL"][w * niwel + count]
    if not 4 <= n <= ncwmax:
        raise ValueError("Unexpected C-1H connection count")
    rows = []
    for j in range(n):
        index = w * ncwmax + j
        start = index * nicon
        if rst["ICON"][start + status] > 0:
            rows.append(
                {
                    "ijk": list(rst["ICON"][start + 1 : start + 4]),
                    "depth_m": rst["SCON"][index * nscon + depth],
                    "water_sm3_d": rst["XCON"][index * nxcon + water],
                    "pressure_bara": rst["XCON"][index * nxcon + pressure],
                }
            )
    if [r["ijk"] for r in rows] != [[26, 44, k] for k in (16, 18, 19, 20)]:
        raise ValueError("Unexpected open C-1H coordinates")
    rates = [r["water_sm3_d"] for r in rows]
    net = math.fsum(rates)
    returned = -math.fsum(q for q in rates if q < 0)
    if not all(
        abs(v) < 1e-5
        for v in (
            net,
            rst["XWEL"][w * nxwel + water],
            report["FWIR"],
            report["WWIR_C-1H"],
        )
    ):
        raise ValueError("Expected zero net injection during the shutdown")
    if returned <= 0.0 or not all(
        math.isclose(returned, report[k], rel_tol=1e-5)
        for k in ("WTIRSEA_C-1H", "FTIRSEA")
    ):
        raise ValueError("Gross water return differs from the Flow SEA summary")
    return {
        "connections": rows,
        "net_water_sm3_d": net,
        "returning_water_sm3_d": returned,
    }

"""HVAC layout reading: rooms, duct ends in rooms, door links."""
import gzip

from ventsim_mcp import hvac, server, vsm

from test_vsm import COLS, _row


def test_hvac_layout_reads_rooms_and_doors(tmp_path):
    rows = [_row(1, "Supply", ("0", "-20", "2.4"), ("5", "5", "2.4"), "1", fan="1"),
            _row(2, "Return", ("15", "5", "2.4"), ("15", "-20", "2.4"), "1")]
    lines = ["4.0\tTest\t1\t0\t0\t0\t0\t0\t0\t0\t0\t0\t 6.0.0.0", "PRESETS", "END\tPRESETS",
             "\t".join(COLS), *rows, "FANS", "1\tTest Fan\t2.8", "0\t200\t0", "END\tFANS",
             "ROOMS",
             "2\t10\t0\t0\t2.4\t0", "5\t0\t0\t0\t10\t10\t10\t10\t0\t0\t0",   # x 0-10 (-dx reading)
             "2\t20\t0\t0\t2.4\t0", "5\t0\t0\t0\t10\t10\t10\t10\t0\t0\t0",   # x 10-20
             "END\tROOMS",
             "DOORS",
             "0\t1\t2.04\t0.82\t0.5\t10\t5\t0\t1",
             "1\t-1\t2.04\t0.82\t0.5\t20\t5\t0\t1",
             "END\tDOORS", "ROLLBACK\tx", "ENDFILE"]
    p = tmp_path / "hvac.vsm"
    p.write_bytes(gzip.compress("\r\n".join(lines).encode("latin-1")))
    m = vsm.parse(str(p))
    lay = hvac.layout(m)
    assert lay["loose_duct_ends"] == 4 and len(lay["end_room"]) == 2
    assert lay["offset_reading"] == "-dx,dy"
    r = server.hvac_layout(str(p))
    assert r["rooms"] == 2 and [d["rooms"] for d in r["door_list"]] == [[0, 1], [1, -1]]
    assert sorted(x["duct_ends"] for x in r["room_list"]) == [1, 1]
    s = hvac.simulate(m)
    assert s["doors_used"] == 2 and s["duct_ends_in_rooms"] == 2

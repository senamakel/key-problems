from twin import *

for pt, D in [(0.2, 4.0), (0.1, 20.0)]:
    for rtol, m in [(1e-10, "DOP853"), (1e-13, "DOP853")]:
        r = twin(pt, D, rtol=rtol, method=m, n=120)
        print(
            pt,
            D,
            m,
            rtol,
            "MH=%.10f RH=%.10f CH=%.10f | pc3/pt=%.5f M3=%.10f R3=%.10f C3=%.10f | pcmin/pt=%.4f margin=%.8f twin=%s"
            % (
                r["MH"],
                r["RH"],
                r["CH"],
                r["pc3"],
                r["M3"],
                r["R3"],
                r["C3"],
                r["pcmin"],
                r["margin"],
                r["twin"],
            ),
        )

import numpy as np, linfd, ana, json
Ts = [(2.5, 0.235), (3.0, 0.25), (4.0, 100/360), (6.0, 0.28), (8.0, 0.28)]
ABSLs = [0.5, 1.0, 1.5, 2.0, 3.0]
ALs = np.round(np.logspace(np.log10(0.1), np.log10(6.0), 61), 4)
out = {}
for T, dx in Ts:
    for ab in ABSLs:
        w = 2*np.pi/T; k = ana.kdisp(w, 3.0); WL = 2*np.pi/k
        Lt = round((34+ab*WL)/dx)*dx
        row = []
        for al in ALs:
            x, e, k, WL, XD0 = linfd.solve(T, 3.0, 0.1, Lt, dx, ab, al)
            m = (x > 6) & (x < 30)
            row.append(ana.sep1(x[m], e[m], k)['Kr'])
        out[f'{T}_{ab}'] = dict(T=T, kh=k*3, ABSL=ab, alpha=list(ALs), Kr=row)
        print(T, round(k*3, 3), ab, 'min Kr %.4f at alpha=%.3f' % (min(row), ALs[int(np.argmin(row))]), flush=True)
json.dump(out, open('linmap.json', 'w'))

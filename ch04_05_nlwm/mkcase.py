"""dataf.txt for a rectangular flume
usage: mkcase.py dir L dx nwall h T S dt tend nout"""
import sys, os
d, L, dx, nw, h, T, S, dt, tend, nout = sys.argv[1:11]
L = float(L); dx = float(dx); nw = int(nw); h = float(h); T = float(T); S = float(S); dt = float(dt)
tend = float(tend); nout = int(nout)
nf = int(round(L/dx)); N1 = nw; N3 = nw; N2 = nf; N4 = nf; N = N1+N2+N3+N4
pts = []
for i in range(N1): pts.append((0.0, -h*i/N1))
for i in range(N4): pts.append((L*i/N4, -h))
for i in range(N3): pts.append((L, -h+h*i/N3))
for i in range(N2): pts.append((L-L*i/N2, 0.0))
os.makedirs(d, exist_ok=True)
with open(d+'/dataf.txt', 'w') as f:
    f.write('%5d%5d%5d%5d%5d\n' % (N, N1, N2, N3, N4)); f.write('%5d\n' % 0)
    def ints(a):
        for k in range(0, len(a), 10): f.write(''.join('%5d' % v for v in a[k:k+10])+'\n')
    ints(list(range(1, N1+1))); ints(list(range(N-N2+1, N+1)))
    for x, y in pts: f.write('%10.4f%10.4f\n' % (x, y))
    f.write('%10.4f%10.4f%10.4f%10.4f\n' % (h, T, S, 9.81))
    f.write('%5d%10.4f%5d\n' % (int(round(tend/dt)), dt, nout))
print(d, 'N=', N, 'dx=%.4f' % (L/nf), 'steps', int(round(tend/dt)))

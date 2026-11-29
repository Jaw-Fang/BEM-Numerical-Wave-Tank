import numpy as np, sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ch02_theory2d'))
from so2 import Wavemaker2, biesel, g
def load11(d):
    a = np.loadtxt(d+'/dataf11.txt', comments='#')
    x = a[:, 0]; e1 = np.conj(a[:, 1]+1j*a[:, 2]); e2 = np.conj(a[:, 4]+1j*a[:, 5])
    return x, e1, e2, a[:, 7]
def theory(h, T, S, kind='piston', N=200, X2=0.0):
    W = Wavemaker2(h, T, 2*S, kind, N=N, X2=X2)
    if N >= 100:
        W2 = Wavemaker2(h, T, 2*S, kind, N=N//2, X2=X2)
        W.A2F_ext = 2*W.A2F - W2.A2F
    return W
def fit(x, e2, K, K2, x1, x2):
    m = (x >= x1) & (x <= x2)
    A = np.c_[np.exp(2j*K*x[m]), np.exp(1j*K2*x[m])]
    c, *_ = np.linalg.lstsq(A, e2[m], rcond=None)
    return c
if __name__ == '__main__':
    d = sys.argv[1]; info = eval(open(d+'/info.txt').read()); kv = info['kv']
    h, T, S = float(kv.get('HD', 1)), float(kv['T']), float(kv['S'])
    kind = 'flap' if kv.get('IWM', '1') == '2' else 'piston'
    W = theory(h, T, S, kind)
    x, e1, e2, mean = load11(d)
    x1, x2 = float(kv.get('FX1', 3)), float(kv.get('FX2', 12))
    c = fit(x, e2, W.K, W.K2, x1, x2)
    m = (x >= x1) & (x <= x2)
    print('a1 BEM %.5f  theory %.5f  (%.2f%%)' % (np.mean(abs(e1[m])), W.A1, 100*(np.mean(abs(e1[m]))/W.A1-1)))
    print('bound %.5f mm  theory %.5f ; free %.5f mm  theory(ext) %.5f ; phase F %.1f vs %.1f deg' % (
        abs(c[0])*1e3, abs(W.A2B)*1e3, abs(c[1])*1e3, abs(W.A2F_ext)*1e3, np.degrees(np.angle(c[1])), np.degrees(np.angle(W.A2F_ext))))

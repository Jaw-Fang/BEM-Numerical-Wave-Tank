# ch06_07_theory3d — second-order directional wavemaker theory (Chapters 6, 7)

| File | Content |
|:---|:---|
| so3.py | oblique (snake) waves from a paddle motion ξ1 = Re{(s0/2) f(z) e^{i(λy−ωt)}}, λ = K sin θ (Chapter 6) |
| so3m.py | sum of same-frequency directional components, e.g. a standing pattern A cos λy in a walled channel (Chapter 7, Section 7.4) |

Both import so2.py from ../ch02_theory2d (path set inside the scripts).

```python
from so3 import Directional2
d = Directional2(h=1.0, T=3.0, s0=0.1, theta_deg=20, kind='piston', N=80)
eta1 = d.eta1(x); eta2 = d.eta2(x)          # multiply by e^{iλy}, e^{2iλy}
from so3m import Multi2
m = Multi2(1.0, 3.0, [(0.05, lam), (0.05, -lam)], kind='piston', N=80)
```

`terms='no_y'` (so3) or `cy=0` (so3m) removes the −ξ,y Φ,y term of the paddle condition. At θ = 0 so3 equals so2. The sinc factor of segmented paddles (6-32) is not included. Book values: a1 = 38.2 mm, |X2| = 1.24 mm (so3 example); |X2,2λ| = 0.32 mm (so3m example).

中文說明：見書中附錄 A.6。

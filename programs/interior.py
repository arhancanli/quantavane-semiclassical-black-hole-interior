# Checks for "Solutions of the semiclassical Einstein equation near the interior of a Schwarzschild black hole".
# Exact (sympy): the Einstein tensor, the conservation law, the Schwarzschild metric. Floating point (numpy): the rest.
# No step of a proof in the paper rests on this program. It tests the formulas on examples and has to reject wrong ones (controls).
import sys, time
import numpy as np, sympy as sp
T0 = time.time(); bad = []
def check(name, ok, info=''):
    print(('ok        ' if ok else 'NOT OK    ')+name+('  '+info if info else ''))
    if not ok: bad.append(name)
def control(name, rejected, info=''):
    print(('rejected  ' if rejected else 'NOT OK    ')+'control: '+name+('  '+info if info else ''))
    if not rejected: bad.append(name)

print('1. Einstein tensor of dt^2 - A^2 dx^2 - B^2 dOmega^2 (exact)')
t, x, th, ph, rs, r = sp.symbols('t x theta phi r_s r', positive=True)
A, B = sp.Function('A')(t), sp.Function('B')(t); X = (t, x, th, ph)
g = [sp.Integer(1), -A**2, -B**2, -B**2*sp.sin(th)**2]
def dg(a, b, c): return sp.diff(g[a], X[c]) if a == b else sp.Integer(0)
Gam = [[[(dg(a, b, c)+dg(a, c, b)-dg(b, c, a))/(2*g[a]) for c in range(4)] for b in range(4)] for a in range(4)]
Ric = [sp.simplify(sum(sp.diff(Gam[a][b][b], X[a])-sp.diff(Gam[a][b][a], X[b])
       + sum(Gam[a][a][e]*Gam[e][b][b]-Gam[a][b][e]*Gam[e][b][a] for e in range(4)) for a in range(4))) for b in range(4)]
R = sp.simplify(sum(Ric[b]/g[b] for b in range(4))); G = [sp.simplify(Ric[b]-g[b]*R/2) for b in range(4)]
Ad, Bd = sp.diff(A, t), sp.diff(B, t)
rho, px, pth = 2*Ad*Bd/(A*B)+(Bd**2+1)/B**2, -2*sp.diff(B, t, 2)/B-(Bd**2+1)/B**2, G[2]/B**2
check('tt and xx components', sp.simplify(G[0]-rho) == 0 and sp.simplify(G[1]/A**2-px) == 0)
check('conservation law', sp.simplify(sp.diff(rho, t)+Ad/A*(rho+px)+2*Bd/B*(rho+pth)) == 0)
control('one times B\'/B in the place of two', sp.simplify(sp.diff(rho, t)+Ad/A*(rho+px)+Bd/B*(rho+pth)) != 0)
F2 = rs/r-1; D = lambda f: -sp.sqrt(F2)*sp.diff(f, r); As, Bs = sp.sqrt(F2), r          # D = d/dt on functions of r
check('the Schwarzschild metric solves the equations without matter', sp.simplify(2*D(As)*D(Bs)/(As*Bs)+(D(Bs)**2+1)/Bs**2) == 0
      and sp.simplify(2*D(D(Bs))/Bs+(D(Bs)**2+1)/Bs**2) == 0)

print('2. Affine length of the radial null geodesics from S in the slab r > r_1 of the Schwarzschild interior')
rS, r1 = 0.5, 0.02; A0 = np.sqrt(1/rS-1); u = (np.arange(200000)+.5)/200000
u0, u1 = np.arcsin(np.sqrt(r1)), np.arcsin(np.sqrt(rS)); rr = np.sin(u0+(u1-u0)*u)**2      # int A dt / A(t_S), dt = dr/A
lam = np.sum(np.sqrt(1/rr-1)*(1/np.sqrt(1/rr-1))*2*np.sqrt(rr*(1-rr)))*(u1-u0)/200000/A0; th0 = 2/rS*A0
check('theta_0 times the length is 2(1 - r_1/r_S)', abs(th0*lam-2*(1-r1/rS)) < 1e-6, 'r_1/r_S = 0.04: %.4f' % (th0*lam))
control('a theorem with 1.9 in the place of 5.6', th0*lam > 1.9)

print('3. Leading coefficients of Jiang and Jiang, arXiv:2607.04386, minimal coupling: r^6 (rho, p_x, p_theta) = (1.193, 2.636, 3.349)/1000')
res = lambda cr, cx, ct: 6*cr+.5*(cr+cx)-2*(cr+ct)                                         # conservation law at order r^-7
check('they satisfy the conservation law at leading order', abs(res(1.193, 2.636, 3.349)) < .01*6*1.193, 'remainder %.3f of terms of size 9' % res(1.193, 2.636, 3.349))
check('r^6 T(k,k) is positive for all null k', 1.193+2.636 > 0 and 1.193+3.349 > 0, '%.2f cos^2 + %.2f sin^2, times 1/1000' % (1.193+2.636, 1.193+3.349))
control('the coefficients with p_x and p_theta exchanged', abs(res(1.193, 3.349, 2.636)) > .1*6*1.193, 'remainder %.2f' % res(1.193, 3.349, 2.636))

print('4. Transformation operator for U(z) = 1 + 2z - z^2 at z = 0.8')
U = lambda s: 1+2*s-s*s; IU = lambda s: s+s*s-s**3/3
def rk(f, y, h, n):
    out = [y]
    for i in range(n):
        k1 = f(i*h, y); k2 = f(i*h+h/2, y+h/2*k1); k3 = f(i*h+h/2, y+h/2*k2); k4 = f(i*h+h, y+h*k3)
        y = y+h/6*(k1+2*k2+2*k3+k4); out.append(y)
    return out
def kernel(sign, n=240, Z=.8):
    h = 2*Z/n; c = np.arange(n+1)*h; K = np.zeros((n+1, n+1)); K[0, :] = sign*IU(c/2)/2      # characteristic coordinates z - y, z + y
    for i in range(n):
        w = U((c[i]+c[:-1]+h)/2)*h*h/16
        for j in range(n): K[i+1, j+1] = ((K[i+1, j]+K[i, j+1])*(1-w[j])-K[i, j]*(1+w[j]))/(1+w[j])
    i = np.arange(n+1); return K[n-i, i], (c[i]-c[n-i])/2
err = {}
for sign in (-1, 1):
    Ky, y = kernel(sign); wt = np.ones(len(y)); wt[[0, -1]] = .5; e = 0
    for p in (.3, 2., 7.):
        s = rk(lambda z, v: np.array([v[1], -(p*p+U(z))*v[0]]), np.array([1, -1j*p]), .8/800, 800)[-1][0]
        e = max(e, abs(s-np.exp(-1j*p*.8)-(wt*Ky*np.exp(-1j*p*y)).sum()*(y[1]-y[0])))
    err[sign] = e
check('exp(-ipz) plus the integral over the kernel solves the mode equation', err[-1] < 1e-4, 'error %.1e' % err[-1])
control('the kernel with the other sign on y = z', err[1] > .1, 'error %.1e' % err[1])

print('5. Prescribed rho and p_x (Section 4 of the paper) on the Schwarzschild interior, r_s = 1, 0.3 < r < 0.7, z = 0 at r = 0.55')
zf = lambda r: r+np.log(1-r); zS = zf(.55); n1, n2 = 60, 130; h1, h2 = (zS-zf(.7))/-n1, (zf(.3)-zS)/n2          # dz = -r dr/(1-r)
h1 = abs(h1); z = np.concatenate([-h1*np.arange(n1, 0, -1), h2*np.arange(n2+1)])
P = np.linspace(0, 22, 1101); p = (P[1:]+P[:-1])/2; dp = P[1]-P[0]; n = len(p)
def modes(l):
    def f(_, Y):
        r = Y[0].real; F = 1/r-1; q = p*p+l*(l+1)*F/r**2+F/r**3                              # B = r, B' = -F, B'' = -F/r^2
        return np.concatenate([[-F], Y[1+n:], -q*Y[1:1+n]])
    y0 = np.concatenate([[.55+0j], (2*p)**-.5+0j, -1j*(p/2)**.5])
    Y = np.array(rk(f, y0, -h1, n1)[::-1]+rk(f, y0, h2, n2)[1:]); return Y[:, 0].real, Y[:, 1:1+n].T, Y[:, 1+n:].T
M = {l: modes(l) for l in (0, 1)}; Br = M[0][0]; A2 = 1/Br-1; Bp = -A2
def comp(l, m):                                                                              # f_l, rho, p_x, p_theta
    _, c, cp = M[l]; W = (2*l+1)/(4*np.pi)*2*m[:, None]*dp/np.pi
    f, fc, k, pp = [(W*u).real.sum(0) for u in (c*c, c*cp, cp*cp, (p**2)[:, None]*c*c)]
    K = (k-2*Bp/Br*fc+Bp**2/Br**2*f)/Br**2; PP = pp/Br**2; Q = l*(l+1)*f/Br**2
    return f, .5*((K+PP)/A2+Q/Br**2), .5*((K+PP)/A2-Q/Br**2), .5*(K-PP)/A2
wd = .13; cen = np.linspace(-.9, .9, 37)
def solve(l, f):                                                                             # m_l such that <psi psi> = f; h is a sum of Gaussians
    H = np.array([wd*np.sqrt(2*np.pi)/np.pi*np.exp(-(2*p*wd)**2/2)*np.exp(2j*p*c) for c in cen])*8*np.pi**2*p/(2*l+1)
    G_ = np.array([comp(l, m)[0] for m in H]).T; co = np.linalg.lstsq(G_, f, rcond=1e-11)[0]
    return (co[:, None]*H).sum(0), np.abs(G_@co-f).max()
def d(u):
    o = np.zeros_like(u); o[:n1+1] = np.gradient(u[:n1+1], h1, edge_order=2); o[n1:] = np.gradient(u[n1:], h2, edge_order=2); return o
def cum(u):
    o = np.zeros_like(u); o[n1+1:] = np.cumsum((u[n1+1:]+u[n1:-1])/2)*h2; o[:n1] = -(np.cumsum(((u[1:n1+1]+u[:n1])/2)[::-1])*h1)[::-1]; return o
tr, ts = 1.1*np.cos(6*z)-.3, .8*np.sin(4*z)+z                                                # arbitrary values for rho and p_x
m1, fit1 = solve(1, Br**4*(tr-ts)/2); f1, r1_, p1_, q1_ = comp(1, m1)
check('l = 1: rho - p_x = 2 f_1/B^4', np.abs(r1_-p1_-2*f1/Br**4).max() < 1e-12)
def zero_part(factor):                                                                       # (B^2 F')' = -(factor B/B')(A^2 B^2 rho)'
    E = A2*Br**2*(tr-r1_); C = -factor*Br/Bp; I_ = C*E-C[n1]*E[n1]-cum(d(C)*E)
    F = cum((I_+(Br**2*(-2*A2*Br*(tr-r1_)/Bp))[n1])/Br**2); return solve(0, Br**2*F)
m0, fit0 = zero_part(2.); f0, r0_, p0_, q0_ = comp(0, m0); ro, pr, pt = r0_+r1_, p0_+p1_, q0_+q1_
check('fits of <psi psi>', max(fit0, fit1) < 1e-5, '%.1e %.1e' % (fit1, fit0))
e = max(np.abs(ro-tr).max(), np.abs(pr-ts).max())
check('rho and p_x take the prescribed values', e < 2e-3, 'error %.1e, size %.1f' % (e, max(np.abs(tr).max(), np.abs(ts).max())))
cons = d(ro)+(ro+pr)/(2*Br**2)*1.0+2*Bp/Br*(ro+pt)                                           # A'/A = 1/(2 r^2)
check('conservation law for this bisolution', np.abs(cons[3:-3]).max() < 1e-2*np.abs(d(ro)).max(), 'relative error %.1e' % (np.abs(cons[3:-3]).max()/np.abs(d(ro)).max()))
rw = comp(0, zero_part(1.)[0])[1]; ew = np.abs(rw+r1_-tr).max()
control('one in the place of two in the equation for F', ew > .05, 'error %.2f' % ew)

print('6. Modes at large frequency, from r = 0.7 with xi = 1, zeta = 0 to r = 0.5')
pg, lg = [a.ravel() for a in np.meshgrid(np.array([0., 3, 10, 30, 60]), np.array([0, 1, 5, 20, 60]))]; L = lg*(lg+1.)
wS = lambda r: np.sqrt(pg**2+L*(1/r-1)/r**2)
sel = wS(.7) > 2.5; pg, L = pg[sel], L[sel]; k = len(pg)
def f6(_, Y):
    r = Y[0].real; F = 1/r-1; return np.concatenate([[-F], Y[1+k:], -(pg**2+L*F/r**2+F/r**3)*Y[1:1+k]])
st = 4000; Y = rk(f6, np.concatenate([[.7+0j], (2*wS(.7))**-.5+0j, -1j*(wS(.7)/2)**.5]), (zf(.5)-zf(.7))/st, st)[-1]
c, cp, w = Y[1:1+k], Y[1+k:], wS(Y[0].real)
b = [np.abs(2*w*np.abs(c)**2-1)*w, np.abs(2/w*np.abs(cp)**2-1)*w, np.abs((c*cp.conj()).real)*w]
check('frequency times the three errors is bounded', max(v.max() for v in b) < 12, 'largest %.2f %.2f %.2f, frequencies up to %.0f' % (b[0].max(), b[1].max(), b[2].max(), w.max()))

print('7. Squeezing: changes of A^2B^2(rho + p_x), A^2B^2(rho + p_theta), A^2B^2 S_tt, summed over 1 <= w <= P, divided by P^4; A^2/B^2 = 0.8')
def sums(al, P, a=.8, dq=.25):
    q = np.arange(-P, P+1e-9, dq); o = np.zeros(3); O = 1-al
    for l in range(int(P/np.sqrt(a))+2):
        w = np.sqrt(q**2+a*l*(l+1)); s = (w >= 1) & (w <= P); w, kk = w[s], q[s]; u = .5*O*w-.5*w
        o += (2*l+1)*dq*np.array([(u+kk**2/(2*w)*(1/O-1)).sum(), (u+a*l*(l+1)/(4*w)*(1/O-1)).sum(), u.sum()])
    return o/P**4
lim = lambda al, a=.8: np.array([-al/2+al/(6*(1-al)), -al/2+al/(6*(1-al)), -al/2])/a
for PP in (20, 40, 80):
    s = sums(.1, PP); check('alpha = 0.1, P = %d: negative and near the limit' % PP, (s < 0).all() and np.abs(s-lim(.1)).max() < 1.2e-3, np.array2string(s, precision=5))
print('          leading change of rho + p_x: %.2e times the fourth power of the physical frequency' % (lim(.1)[0]*.8/(8*np.pi**2)))
s = sums(.7, 40); control('alpha = 0.7: the first two sums are not negative', (s[:2] > 0).all(), np.array2string(s, precision=5))
print('time %.1f s' % (time.time()-T0))
print('RESULT ALL CHECKS PASSED' if not bad else 'RESULT CHECKS FAILED: '+'; '.join(bad)); sys.exit(1 if bad else 0)

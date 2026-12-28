"""Figure 4 and figure S2 of the paper, drawn from matlab/threed/results/planar_beam.mat (run_planar_beam.m).
All quantities are computed in MATLAB. This script only draws them.

Usage: python fig_from_matlab.py [output_dir] [results_dir]"""
import os, sys, numpy as np, scipy.io as sio, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, '..'), '')
res = sys.argv[2] if len(sys.argv) > 2 else os.path.join(here, '..', '..', 'matlab', 'threed', 'results')
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Liberation Serif', 'Times New Roman', 'DejaVu Serif'],
                     'font.size': 9, 'axes.linewidth': 0.6, 'mathtext.fontset': 'stix', 'pdf.fonttype': 42, 'ps.fonttype': 42})
C1, C2, C3 = '#1f4e79', '#c0504d', '#7f7f7f'
m = sio.loadmat(res + '/planar_beam.mat', squeeze_me=True, struct_as_record=False)
d, ins = m['D'].base, np.atleast_1d(m['R'].insertion)


def rot(Q, ang): c, s = np.cos(ang), np.sin(ang); return Q @ np.array([[c, s], [-s, c]])


def walls(Q, R):   # lumen outline for drawing: offset the centreline by R along the node normal
    e = np.diff(Q, axis=0); tt = np.vstack([e[:1], 0.5 * (e[1:] + e[:-1]), e[-1:]])
    tt /= np.linalg.norm(tt, axis=1)[:, None]; n = np.stack([-tt[:, 1], tt[:, 0]], 1)
    return Q + R[:, None] * n, Q - R[:, None] * n


# ---- Figure 4
P, Pv, Pw, R = d.P[:, :2], d.Pv[:, :2], d.Pw[:, :2], d.R
T = P[-1] - P[-2]; ang = np.pi / 2 - np.arctan2(T[1], T[0])
P_, Pv_, Pw_ = rot(P, ang), rot(Pv, ang), rot(Pw, ang)
J = np.atleast_1d(d.contact_nodes).astype(int)             # wire node numbers j (0 = sheath)
fig, ax = plt.subplots(1, 3, figsize=(7.2, 4.2), gridspec_kw={'width_ratios': [0.9, 1.25, 1.25]})
a = ax[0]
for Q, col, lab in [(P_, C3, 'State 1'), (Pv_, C1, 'State 2')]:
    w1, w2 = walls(Q, R); a.plot(w1[:, 0], w1[:, 1], color=col, lw=0.8, label=lab); a.plot(w2[:, 0], w2[:, 1], color=col, lw=0.8)
a.plot(Pw_[:, 0], Pw_[:, 1], color=C2, lw=1.2, label='wire')
a.plot(Pw_[J, 0], Pw_[J, 1], 'o', ms=2.2, color='k', label='contact')
a.annotate('tip', Pw_[-1], xytext=(9, 0), textcoords='offset points', fontsize=8, va='center')
a.annotate('sheath', Pw_[0], xytext=(8, -4), textcoords='offset points', fontsize=8)
x0, y0 = P_[:, 0].min() - 2, P_[-1, 1] - 60
a.plot([x0, x0 + 50], [y0, y0], color='k', lw=1.2); a.text(x0 + 25, y0 + 4, '50 mm', ha='center', fontsize=7)
a.set_aspect('equal'); a.axis('off'); a.legend(loc='upper center', fontsize=7, frameon=False, bbox_to_anchor=(0.5, 0.02), ncol=2)
a.set_title('A', loc='left', fontweight='bold')
a = ax[1]; s = d.s_w
a.plot(s, d.cum_kkt, color=C1, lw=1.4, label='multipliers')
a.plot(s, d.cum_line_vec, color=C2, lw=1.0, ls='--', label='from the wire shape, $H=0$')
sx = float(d.s_leaves_iliac)
a.axvline(sx, ymax=0.86, color=C3, lw=0.6, ls=':'); a.text(sx + 3, 0.05 * d.cum_kkt[-1], 'wire leaves iliac', fontsize=7, color=C3)
a.set_xlabel('arc length along the wire $s$ (mm)'); a.set_ylabel('cumulative wall reaction (N)')
a.set_ylim(top=1.18 * d.cum_kkt[-1]); a.legend(fontsize=7, frameon=False, loc='upper left'); a.set_title('B', loc='left', fontweight='bold')
a = ax[2]; h = float(d.h); se = (np.arange(len(d.He)) + 0.5) * h
a.plot(se[1:], -d.halfBk2[1:], color=C2, lw=1.0, label=r'$-\frac{1}{2}B\kappa^2$')
a.plot(se[1:], d.He[1:], color='k', lw=0.9, label='material force $H$ from multipliers')
a.axhline(0, color=C3, lw=0.5); a.set_xlabel('arc length along the wire $s$ (mm)'); a.set_ylabel('force (N)')
a.legend(fontsize=7, frameon=False, loc='lower right', bbox_to_anchor=(1.03, 0.02)); a.set_title('C', loc='left', fontweight='bold')
for a in ax[1:]: a.spines[['top', 'right']].set_visible(False)
fig.tight_layout(); fig.savefig(out + 'fig_equilibrium.pdf'); fig.savefig(out + 'fig_equilibrium.png', dpi=600)

# ---- Figure S2: the wire advanced from the sheath, each equilibrium started from the previous one
L = np.array([q.ell for q in ins]); E = np.array([q.E for q in ins]); H = np.array([q.H for q in ins])
fig, ax = plt.subplots(2, 1, figsize=(3.9, 3.6), sharex=True)
ax[0].plot(L, E, 'o-', color=C1, ms=2.5, lw=0.9); ax[0].set_ylabel('energy (N mm)')
ax[1].plot(L, H, 'o-', color='k', ms=2.5, lw=0.9); ax[1].axhline(0, color=C3, lw=0.5); ax[1].set_ylabel('material force $H$ (N)')
ax[1].set_xlabel('length of wire in the vessel $\\ell$ (mm)')
for a, t in zip(ax, 'AB'):
    a.axvline(float(d.s_last_contact), color=C3, lw=0.6, ls=':'); a.spines[['top', 'right']].set_visible(False)
    a.set_title(t, loc='left', fontweight='bold', fontsize=9)
fig.tight_layout(); fig.savefig(out + 'fig_length.pdf'); fig.savefig(out + 'fig_length.png', dpi=600)
print('ok')

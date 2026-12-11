"""Phase A: oval midline + banking table from banded ring mask and 1.5 ft DEM (local ftUS frame)."""
import numpy as np, csv
from scipy.ndimage import gaussian_filter1d, median_filter, map_coordinates, gaussian_filter
from scipy.interpolate import splprep, splev
E = np.load('bank_polar_edges.npy'); th, ri, ro = E.T; cx, cy = 5.8, -10.4; nb = len(th)
mi = median_filter(ri, 81, mode='wrap'); ri2 = gaussian_filter1d(np.where(np.abs(ri-mi) > 6, mi, ri), 3, mode='wrap')
w = ro - ri; mw = median_filter(w, 161, mode='wrap')
bad = (w - mw) > 8
w2 = gaussian_filter1d(np.where(bad, mw, w), 4, mode='wrap')
ro2 = ri2 + w2
print('width outliers fixed', bad.sum())
O = np.c_[cx+ro2*np.cos(th), cy+ro2*np.sin(th)]; I = np.c_[cx+ri2*np.cos(th), cy+ri2*np.sin(th)]
M = (O+I)/2
tck, u = splprep([np.r_[M[:, 0], M[0, 0]], np.r_[M[:, 1], M[0, 1]]], s=nb*1.0, per=True)
uu = np.linspace(0, 1, 20000, endpoint=False); X, Y = splev(uu, tck); dX, dY = splev(uu, tck, der=1)
L = np.r_[0, np.cumsum(np.hypot(np.diff(np.r_[X, X[0]]), np.diff(np.r_[Y, Y[0]])))]
print('midline %.0f ft = %.3f mi' % (L[-1], L[-1]/5280))
nn = np.hypot(dX, dY); nx, ny = -dY/nn, dX/nn
if np.dot([nx[0], ny[0]], [cx-X[0], cy-Y[0]]) < 0: nx, ny = -nx, -ny
g = np.load('dem_1p5ft.npy'); gs = gaussian_filter(g, 0.7); res = 1.5; gx0, gy0 = -1800, -1600
st = np.arange(0, L[-1], 2.0); ix = np.minimum(np.searchsorted(L[:-1], st), len(X)-1); d = np.arange(-70, 70.01, 1.0)
prof = np.array([map_coordinates(gs, [(Y[i]+d*ny[i]-gy0)/res, (X[i]+d*nx[i]-gx0)/res], order=1) for i in ix])
np.savez('oval_midline_profiles.npz', st=st, d=d, prof=prof, X=X[ix], Y=Y[ix], nx=nx[ix], ny=ny[ix], L=L[-1])
sel = (d >= -20) & (d <= 15); bank = []; rms = []; wid = []; zmid = []
for p in prof:
    c = np.polyfit(d[sel], p[sel], 1); bank.append(np.degrees(np.arctan(-c[0]))); line = np.polyval(c, d)
    rms.append(np.std((p-line)[sel])); zmid.append(np.polyval(c, 0)); dev = np.abs(p-line)
    j = np.nonzero(d == 0)[0][0]; lo = hi = j
    while lo > 0 and dev[lo-1] < 0.35: lo -= 1
    while hi < len(d)-1 and dev[hi+1] < 0.35: hi += 1
    wid.append((d[lo], d[hi]))
bank, rms, zmid, wid = map(np.array, (bank, rms, zmid, wid)); bs = gaussian_filter1d(bank, 5, mode='wrap')
hd = np.unwrap(np.arctan2(np.gradient(Y[ix]), np.gradient(X[ix]))); k = np.abs(np.gradient(gaussian_filter1d(hd, 10, mode='wrap'), 2.0))
turn = k > 0.0008
with open('oval_banking_table.csv', 'w', newline='') as f:
    wr = csv.writer(f); wr.writerow(['station_ft', 'x_ft_local', 'y_ft_local', 'z_mid_ft', 'bank_deg', 'bank_deg_smooth', 'planar_outer_ft', 'planar_inner_ft', 'fit_rms_ft', 'in_turn'])
    for i in range(len(st)): wr.writerow([st[i], round(X[ix][i], 2), round(Y[ix][i], 2), round(zmid[i], 2), round(bank[i], 2), round(bs[i], 2), wid[i][0], wid[i][1], round(rms[i], 3), int(turn[i])])
np.save('oval_midline_xy.npy', np.c_[X[ix], Y[ix], zmid, bank])
seg = np.cumsum(np.r_[0, np.diff(turn.astype(int)) != 0])
for s in np.unique(seg):
    m = seg == s
    if m.sum() < 25: continue
    print(f"{'TURN' if turn[m][0] else 'strt'} st {st[m][0]:5.0f}-{st[m][-1]:5.0f} bank med {np.median(bank[m]):5.1f} p5-95 {np.percentile(bank[m],5):4.1f}-{np.percentile(bank[m],95):4.1f} planar w {np.median(wid[m][:,1]-wid[m][:,0]):4.0f} rms {rms[m].mean():.2f}")

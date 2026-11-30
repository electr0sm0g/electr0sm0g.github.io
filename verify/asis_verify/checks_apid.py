"""The telemetry page: claims of asis-apid.html, apid_viz_data.json (the data the page embeds) and the
telemetry sentences of README.md and index.html, recomputed from the raw A Sign in Space capture.

Primary data (ctx.raw = a clone of github.com/BatchDrake/ASignInSpace):
  TM/artifacts/frames.bin            6591 CCSDS TM frames of 1115 B (8920 bits)
  SPP/artifacts/encap_001.bin        the virtual-channel-0 packet stream (idle APID 0x7FF included)
  APID_Streams/artifacts/spp.csv     one row per non-idle packet (the community's "packet log")
  APID_Streams/artifacts/APID/*.bin  per-APID payload streams
  PHY/artifacts/ExoMars_*.log        receiver log: only its first time stamp is read (no RF processing)

Everything is decoded here from frames.bin upwards: the frames are de-encapsulated as TM/tools/deencap.c
does, the space packets are parsed from the rebuilt stream (which must equal encap_001.bin), and spp.csv
and the APID files serve only as cross-checks. Conventions: "@N" on the site is a byte offset in the packet
data field after the 10-byte PUS header (data[10 + N]); OBT is the CUC 4+2 time of the PUS header
(data[4:10]); the APID-0 time packets carry P-field 0x2E then CUC 4+2. Page times (timeline, TC lanes,
dump plot) count from the first packet, OBT 227049675.8; $.quat counts from $.session.t0 = 227049675.
"""
from __future__ import annotations

import base64
import binascii
import collections
import csv
import datetime as dt
import hashlib
import json
import math
import re
import struct
import zlib

import numpy as np

from .core import (FAIL, INFO, PASS, SKIP, WARN, claim, expect, expect_close, expect_eq, expect_rounds_to,
                   parse_number)

PAGE, DATA, README, INDEX = 'asis-apid.html', 'apid_viz_data.json', 'README.md', 'index.html'
S_FR = 'Telemetry page: frames and packets'
S_SES = 'Telemetry page: session, timeline and uplink'
S_MEM = 'Telemetry page: memory dumps'
S_ATT = 'Telemetry page: attitude (0x0b3)'
S_TH = 'Telemetry page: thermal (0x0f3)'
S_CARD = 'Telemetry page: APID cards'
S_IDLE = 'Telemetry page: idle stream (0x7FF)'
S_EPO = 'Telemetry page: time and epoch'

FRAME_LEN = 1115
T0 = 227049675                                  # $.session.t0
LAUNCH = dt.datetime(2016, 3, 14, 9, 31, 42)    # TGO launch, UTC (public record)
ARCSEC = 180 / math.pi * 3600


class MissingCapture(Exception):
    pass


def tclaim(id, section, title, quotes=(), cost='fast'):
    """claim() for checks that need the raw capture: a missing file gives SKIP, not ERROR."""
    def deco(fn):
        def run(ctx):
            try:
                return fn(ctx)
            except MissingCapture as e:
                return SKIP(f'raw capture not found: {e}')
        run.__name__ = fn.__name__
        run.__module__ = fn.__module__
        return claim(id, section, title, quotes, cost)(run)
    return deco


def _path(ctx, rel):
    p = ctx.raw / rel
    if not p.exists():
        raise MissingCapture(rel)
    return p


# ================================================================== layer 1: TM frames
def frames(ctx):
    def load():
        b = np.fromfile(_path(ctx, 'TM/artifacts/frames.bin'), dtype=np.uint8)
        n = len(b) // FRAME_LEN
        F = b[:n * FRAME_LEN].reshape(n, FRAME_LEN)
        h1 = (F[:, 0].astype(np.int64) << 8) | F[:, 1]
        dfs = (F[:, 4].astype(np.int64) << 8) | F[:, 5]
        return dict(F=F, n=n, rest=len(b) - n * FRAME_LEN, version=h1 >> 14, scid=(h1 >> 4) & 0x3FF,
                    vcid=(h1 >> 1) & 7, ocf=h1 & 1, mc=F[:, 2].astype(int), vc=F[:, 3].astype(int),
                    sh=dfs >> 15, fhp=dfs & 0x7FF)
    return ctx.data(('apid', 'frames'), load)


def fecf_ok(ctx):
    """CRC-16-CCITT (init 0xFFFF) of every frame but its last two bytes, against those two bytes."""
    def run():
        F = frames(ctx)['F']
        return int(sum(binascii.crc_hqx(row[:-2].tobytes(), 0xFFFF) == ((int(row[-2]) << 8) | int(row[-1]))
                       for row in F))
    return ctx.data(('apid', 'fecf'), run)


def vc0(ctx):
    """The VC0 byte stream rebuilt as TM/tools/deencap.c does (the first frame skips its first-header pointer;
    a lost frame would start a new file), with the stream offset where each VC0 frame's data begins."""
    def build():
        fr = frames(ctx)
        buf, starts, idx, lost, prev, first = bytearray(), [], [], 0, None, True
        for i in range(fr['n']):
            if fr['vcid'][i] != 0:
                continue
            vcc = fr['vc'][i]
            if not first and ((vcc - 1) & 0xFF) != prev:
                lost += 1
            ptr = int(fr['fhp'][i])
            if ptr in (2046, 2047):
                ptr = 0
            skip = ptr if first else 0
            starts.append(len(buf))
            idx.append(i)
            buf += fr['F'][i, 6 + skip:FRAME_LEN - 6].tobytes()
            prev, first = vcc, False
        return dict(buf=bytes(buf), starts=starts, frame_of_start=idx, lost=lost)
    return ctx.data(('apid', 'vc0'), build)


# ================================================================== layer 2: space packets
def cuc(b):
    return int.from_bytes(bytes(b[0:4]), 'big') + int.from_bytes(bytes(b[4:6]), 'big') / 65536.0


def packets(ctx):
    """Every space packet of the VC0 stream (idle included) as arrays, and the non-idle ones as dicts."""
    def build():
        v = vc0(ctx)
        buf = v['buf']
        n = len(buf)
        offs, lens = [], []
        p = 0
        while p + 6 <= n:
            ln = ((buf[p + 4] << 8) | buf[p + 5]) + 1
            if p + 6 + ln > n:
                break
            offs.append(p)
            lens.append(ln)
            p += 6 + ln
        offs = np.array(offs)
        lens = np.array(lens)
        hb = np.frombuffer(buf, dtype=np.uint8)
        h0, h1, h2, h3 = (hb[offs + k].astype(np.int64) for k in range(4))
        apid = ((h0 & 7) << 8) | h1
        starts = np.array(v['starts'])
        frame = np.array(v['frame_of_start'])[np.searchsorted(starts, offs, side='right') - 1]
        out = []
        for k in np.nonzero(apid != 0x7FF)[0]:
            o, ln = int(offs[k]), int(lens[k])
            d = buf[o + 6:o + 6 + ln]
            r = dict(k=int(k), off=o, apid=int(apid[k]), type=int((h0[k] >> 4) & 1), sec=int((h0[k] >> 3) & 1),
                     flags=int(h2[k] >> 6), seq=int(((h2[k] & 0x3F) << 8) | h3[k]), len=ln, data=d,
                     frame=int(frame[k]), hdr=buf[o:o + 6])
            if r['sec']:
                r.update(svc=d[1], sub=d[2], dest=d[3], t=cuc(d[4:10]))
                if d[1] == 3 and d[2] in (25, 26):
                    r['sid'] = int.from_bytes(d[10:14], 'big')
            else:
                r.update(svc=None, sub=None, dest=None, pfield=d[1], t=cuc(d[2:8]))
            out.append(r)
        idle = np.nonzero(apid == 0x7FF)[0]
        return dict(offs=offs, lens=lens, apid=apid, frame=frame, end=p, tail=n - p, P=out, idle=idle,
                    sec=(h0 >> 3) & 1)
    return ctx.data(('apid', 'packets'), build)


def P(ctx):
    return packets(ctx)['P']


def sel(ctx, apid, sid=None):
    return ctx.data(('apid', 'sel', apid, sid),
                    lambda: [r for r in P(ctx) if r['apid'] == apid and (sid is None or r.get('sid') == sid)])


def t_first(ctx):
    return ctx.data(('apid', 't_first'), lambda: min(r['t'] for r in P(ctx)))


def idle_words(ctx):
    def build():
        pk = packets(ctx)
        buf = vc0(ctx)['buf']
        return [buf[int(o) + 6:int(o) + 6 + int(l)] for o, l in zip(pk['offs'][pk['idle']], pk['lens'][pk['idle']])]
    return ctx.data(('apid', 'idle'), build)


def csv_rows(ctx):
    def load():
        rows = []
        with open(_path(ctx, 'APID_Streams/artifacts/spp.csv'), newline='') as fh:
            for r in csv.reader(fh):
                rows.append((int(r[0], 16), int(r[1], 16), int(r[2]), bytes.fromhex(r[3].replace(' ', ''))))
        return rows
    return ctx.data(('apid', 'csv'), load)


# ================================================================== field helpers
def f32(b):
    return struct.unpack('>f', bytes(b))[0]


def u(b):
    return int.from_bytes(bytes(b), 'big')


def pl(r, off, n):
    """payload field @off in the site's convention: offset after the 10-byte PUS header"""
    return r['data'][10 + off:10 + off + n]


def F32(rows, off):
    return np.array([f32(pl(r, off, 4)) for r in rows])


def U(rows, off, n):
    return np.array([u(pl(r, off, n)) for r in rows])


def times(rows):
    return np.array([r['t'] for r in rows])


def hexlist(xs):
    return [f'0x{x:x}' for x in xs]


def dumps(ctx):
    """APID 0x017 TM(6,6): memory ID, start address, length, data, ISO checksum (address order = time order)."""
    def build():
        out = []
        for r in sel(ctx, 0x17):
            d = r['data']
            n = u(d[15:19])
            out.append(dict(t=r['t'], mem=d[10], addr=u(d[11:15]), n=n, data=bytes(d[19:19 + n]),
                            ck=bytes(d[19 + n:21 + n]), head=bytes(d[10:19]), dest=r['dest']))
        return out
    return ctx.data(('apid', 'dumps'), build)


def iso16(data):
    """ISO 8473 checksum octets (ECSS-E-70-41A, annex A) for the given octets."""
    c0 = c1 = 0
    for b in data:
        c0 = (c0 + b) % 255
        c1 = (c1 + c0) % 255
    x = (-(c0 + c1)) % 255
    return bytes([x or 255, c1 or 255])


def iso16_verify(data_and_ck):
    """second method: the running sums over data + checksum are both zero (mod 255)"""
    c0 = c1 = 0
    for b in data_and_ck:
        c0 = (c0 + b) % 255
        c1 = (c1 + c0) % 255
    return c0 == 0 and c1 == 0


def acks(ctx):
    """Service-1 packets with the TC they verify (TC packet ID / sequence control at payload @0..@3)."""
    def build():
        out = []
        for r in P(ctx):
            if r['svc'] != 1:
                continue
            d = r['data']
            out.append(dict(r=r, apid=r['apid'], sub=r['sub'], t=r['t'], tc_apid=u(d[10:12]) & 0x7FF,
                            tc_seq=u(d[12:14]) & 0x3FFF, dest=r['dest']))
        return out
    return ctx.data(('apid', 'acks'), build)


def tcs(ctx):
    """{(tc_apid, tc_seq): {subservice: OBT}}"""
    def build():
        T = collections.defaultdict(dict)
        for a in acks(ctx):
            T[(a['tc_apid'], a['tc_seq'])][a['sub']] = a['t']
        return dict(T)
    return ctx.data(('apid', 'tcs'), build)


def on_grid(t):
    """is an OBT on the 0.1-s scheduler grid (within 1.5 fine-time units)?"""
    f = (t - math.floor(t)) * 10
    return abs(f - round(f)) * 0.1 < 1.5 / 65536


# ---------------------------------------------------------------- attitude
def qmul(a, b):
    w1, x1, y1, z1 = a
    w2, x2, y2, z2 = b
    return np.array([w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2, w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
                     w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2, w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2])


def qconj(q):
    return q * np.array([1, -1, -1, -1])


def rotm(q):
    """matrix of the page's qrot(): body -> inertial for a scalar-first quaternion"""
    w, x, y, z = q / np.linalg.norm(q)
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
                     [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
                     [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]])


def angle(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return math.degrees(math.acos(max(-1.0, min(1.0, float(a @ b / np.linalg.norm(a) / np.linalg.norm(b))))))


def attitude(ctx):
    """0x0b3 sid 0xaa (4 s): quaternion data[36:52] (payload @26), body rates @42/46/50, array angles @16/@20;
    0xab (12 s): inertial Earth @7/11/15 and Sun @19/23/27 unit vectors. Per-step rotations for the slew."""
    def build():
        S = sel(ctx, 0xB3, 0xAA)
        Q = np.array([[f32(r['data'][36 + 4 * k:40 + 4 * k]) for k in range(4)] for r in S])
        W = np.array([[f32(pl(r, 42 + 4 * k, 4)) for k in range(3)] for r in S])
        t = times(S)
        R = np.array([rotm(q) for q in Q])
        steps, axes_b = [], []
        for i in range(len(Q) - 1):
            dq = qmul(qconj(Q[i]), Q[i + 1])
            if dq[0] < 0:
                dq = -dq
            steps.append(2 * math.degrees(math.atan2(np.linalg.norm(dq[1:]), dq[0])))
            axes_b.append(dq[1:] / np.linalg.norm(dq[1:]))
        dqn = qmul(qconj(Q[0]), Q[-1])
        net = 2 * math.degrees(math.atan2(np.linalg.norm(dqn[1:]), abs(dqn[0])))
        AB = sel(ctx, 0xB3, 0xAB)
        sun = np.array([[f32(pl(r, o, 4)) for o in (19, 23, 27)] for r in AB])
        earth = np.array([[f32(pl(r, o, 4)) for o in (7, 11, 15)] for r in AB])
        return dict(S=S, Q=Q, W=W, t=t, R=R, steps=np.array(steps), axes_b=np.array(axes_b), net=net,
                    rates=np.array(steps) / np.diff(t), t_ab=times(AB), sun=sun, earth=earth)
    return ctx.data(('apid', 'att'), build)


def sign_continuous(Q):
    """q and -q are the same attitude: flip samples so consecutive quaternions have a positive dot product
    (the 0xaa series has one such flip, between samples 89 and 90)"""
    Q = Q.copy()
    for i in range(1, len(Q)):
        if Q[i] @ Q[i - 1] < 0:
            Q[i] = -Q[i]
    return Q


def kin_rates(Q, t, scheme):
    """body rates from the quaternions: omega = 2 conj(q) qdot (vector part)"""
    Q = sign_continuous(Q)
    if scheme == 'central':
        om = [2 * qmul(qconj(Q[i]), (Q[i + 1] - Q[i - 1]) / (t[i + 1] - t[i - 1]))[1:] for i in range(1, len(Q) - 1)]
        return np.array(om), slice(1, len(Q) - 1)
    om = []
    for i in range(len(Q) - 1):
        qm = (Q[i] + Q[i + 1]) / 2
        om.append(2 * qmul(qconj(qm / np.linalg.norm(qm)), (Q[i + 1] - Q[i]) / (t[i + 1] - t[i]))[1:])
    return np.array(om), None


# ---------------------------------------------------------------- thermal
def therm(ctx):
    """0x0f3 sid 0x87: data[15] index, [16:117] enable flags, [117:521] raw ohm f32, [521:925] degC f32."""
    def build():
        S = sel(ctx, 0xF3)
        EN = np.array([[r['data'][16 + i] for i in range(101)] for r in S])
        RAW = np.array([[f32(r['data'][117 + 4 * i:121 + 4 * i]) for i in range(101)] for r in S])
        ENG = np.array([[f32(r['data'][521 + 4 * i:525 + 4 * i]) for i in range(101)] for r in S])
        rawbytes = {}
        for r in S:
            for i in range(101):
                rb, eb = bytes(r['data'][117 + 4 * i:121 + 4 * i]), bytes(r['data'][521 + 4 * i:525 + 4 * i])
                if 5000 < f32(rb) < 5e6 and f32(eb) > -80:
                    rawbytes[rb] = f32(eb)
        # Steinhart-Hart through the unique NTC (raw, degC) points: the 0x0f3 calibration curve
        pts = sorted(set((a, b) for a, b in zip(RAW.ravel(), ENG.ravel()) if 5000 < a < 5e6 and b > -80))
        Rr = np.array([a for a, _ in pts])
        Tk = np.array([b for _, b in pts]) + 273.15
        L = np.log(Rr)
        coef, *_ = np.linalg.lstsq(np.vstack([np.ones_like(L), L, L ** 3]).T, 1 / Tk, rcond=None)
        sh_res = float(np.abs(1 / (coef[0] + coef[1] * L + coef[2] * L ** 3) - Tk).max())
        return dict(EN=EN, RAW=RAW, ENG=ENG, idx=[r['data'][15] for r in S], t=times(S), rows=S,
                    rawbytes=rawbytes, sh=coef, sh_res=sh_res, span=(float(Rr.min()), float(Rr.max())))
    return ctx.data(('apid', 'therm'), build)


def ntc_temp(ctx, ohm):
    c = therm(ctx)['sh']
    L = np.log(np.asarray(ohm, float))
    return 1 / (c[0] + c[1] * L + c[2] * L ** 3) - 273.15


def single_beta(ctx, exclude=(9, 19, 38, 64, 90, 51, 56)):
    """least-squares ln R = a + B/T over the pooled (raw, degC) pairs of the channels kept"""
    th = therm(ctx)
    ch = [i for i in range(101) if i not in exclude]
    R, T = th['RAW'][:, ch].ravel(), th['ENG'][:, ch].ravel() + 273.15
    B, a = np.polyfit(1 / T, np.log(R), 1)
    return float(B), float(math.exp(a + B / 298.15))


# ---------------------------------------------------------------- ephemeris (light time)
# JPL "Approximate Positions of the Major Planets" (E. M. Standish), Table 1, valid 1800-2050:
# a, e, I, L, long. peri., long. node and their rates per Julian century.
EL = {'em': ([1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0],
             [0.00000562, -0.00004392, -0.01294668, 35999.37244981, 0.32327364, 0.0]),
      'mars': ([1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891],
               [0.00001847, 0.00007882, -0.00813131, 19140.30268499, 0.44441088, -0.29257343])}
AU_LIGHT_S = 499.004784


def helio(body, jd):
    T = (jd - 2451545.0) / 36525.0
    a, e, I, Lm, wb, Om = [x + y * T for x, y in zip(*EL[body])]
    w = math.radians(wb - Om)
    Om, I = math.radians(Om), math.radians(I)
    M = math.radians((Lm - wb + 180) % 360 - 180)
    E = M
    for _ in range(30):
        E -= (E - e * math.sin(E) - M) / (1 - e * math.cos(E))
    xp, yp = a * (math.cos(E) - e), a * math.sqrt(1 - e * e) * math.sin(E)
    return np.array([(math.cos(w) * math.cos(Om) - math.sin(w) * math.sin(Om) * math.cos(I)) * xp
                     + (-math.sin(w) * math.cos(Om) - math.cos(w) * math.sin(Om) * math.cos(I)) * yp,
                     (math.cos(w) * math.sin(Om) + math.sin(w) * math.cos(Om) * math.cos(I)) * xp
                     + (-math.sin(w) * math.sin(Om) + math.cos(w) * math.cos(Om) * math.cos(I)) * yp,
                     (math.sin(w) * math.sin(I)) * xp + (math.cos(w) * math.sin(I)) * yp])


def jd_of(utc):
    return (utc - dt.datetime(2000, 1, 1, 12)).total_seconds() / 86400 + 2451545.0 + 69.2 / 86400  # TT ~ UTC + 69.2 s


def owlt(rx_utc):
    """one-way light time Mars -> Earth for a signal received at rx_utc (s, AU)"""
    jd, tau = jd_of(rx_utc), 0.0
    for _ in range(4):
        d = helio('mars', jd - tau / 86400) - helio('em', jd)
        tau = float(np.linalg.norm(d)) * AU_LIGHT_S
    return tau, float(np.linalg.norm(d))


def capture_start(ctx):
    """first time stamp of the receiver log (column 1 = MJD UTC); the file is not otherwise processed"""
    def read():
        logs = sorted((ctx.raw / 'PHY/artifacts').glob('ExoMars_TGO_*.log')) if (ctx.raw / 'PHY/artifacts').exists() else []
        if not logs:
            raise MissingCapture('PHY/artifacts/ExoMars_TGO_*.log')
        with open(logs[0]) as fh:
            mjd = float(fh.readline().split(',')[0])
        return mjd, dt.datetime(1858, 11, 17) + dt.timedelta(days=mjd), logs[0].name
    return ctx.data(('apid', 'capture'), read)


def obt_frame_fit(ctx):
    """OBT of every non-idle packet against the index of the frame that carries its first byte."""
    def fit():
        f = np.array([r['frame'] for r in P(ctx)], float)
        t = np.array([r['t'] for r in P(ctx)])
        (b, a), *_ = np.linalg.lstsq(np.vstack([f, np.ones_like(f)]).T, t, rcond=None)
        res = t - (b * f + a)
        return dict(slope=float(b), icpt=float(a), rmin=float(res.min()), rmax=float(res.max()))
    return ctx.data(('apid', 'obtfit'), fit)


# ---------------------------------------------------------------- PN9
def pn9_bits(reverse=False):
    """one period of the ITU-T O.150 PN9 m-sequence x^9 + x^5 + 1: s[n] = s[n-5] xor s[n-9]
    (reverse=True: the reciprocal recurrence s[n] = s[n-4] xor s[n-9], used as a control)"""
    st, s = [1] * 9, []
    for _ in range(511):
        s.append(st[-1])
        fb = st[8] ^ (st[3] if reverse else st[4])
        st = [fb] + st[:-1]
    return s


def pn9_analysis(ctx):
    def run():
        words = [int.from_bytes(w, 'big') for w in idle_words(ctx)]
        ss = pn9_bits() * 3
        win = lambda ph, n=64: int(''.join(map(str, ss[ph:ph + n])), 2)
        W = {win(ph): ph for ph in range(511)}
        ph = [W.get(w) for w in words]
        stride = collections.Counter((b - a) % 511 for a, b in zip(ph, ph[1:]) if a is not None and b is not None)
        fails = [i for i, w in enumerate(words) if w not in W]
        tables = {n: collections.defaultdict(list) for n in range(12, 65)}
        for n in tables:
            for p_ in range(511):
                tables[n][win(p_, n)].append(p_)
        cls = collections.Counter()
        for i in fails:
            a = ph[i - 1] if i > 0 else None
            if a is None:
                cls['no previous phase'] += 1
                continue
            pred = (a + 113) % 511
            x = words[i] ^ win(pred)
            k = 64 - x.bit_length()
            n = 64 - k
            if n < 12:
                cls['suffix < 12 bits'] += 1
                continue
            h = tables[n].get(words[i] & ((1 << n) - 1), [])
            if len(h) == 1 and 0 < (h[0] - (pred + k)) % 511 < 64:
                cls['one splice'] += 1
            elif h:
                cls['other splice'] += 1
            else:
                cls['not one splice'] += 1
        # controls: the reciprocal polynomial, LSB-first, inverted
        ctrl = {}
        for name, bits in (('x9+x4+1', pn9_bits(True)), ('inverted', [1 - b for b in pn9_bits()])):
            s3 = bits * 2
            Wc = {int(''.join(map(str, s3[p_:p_ + 64])), 2) for p_ in range(511)}
            ctrl[name] = sum(1 for w in words if w in Wc)
        lsb = {int.from_bytes(bytes(int(f'{b:08b}'[::-1], 2) for b in v.to_bytes(8, 'big')), 'big') for v in W}
        ctrl['LSB-first'] = sum(1 for w in words if w in lsb)
        return dict(n=len(words), match=len(words) - len(fails), stride=stride, fails=len(fails), cls=cls, ctrl=ctrl)
    return ctx.data(('apid', 'pn9'), run)


# ---------------------------------------------------------------- site data
def site(ctx):
    return ctx.json_file(DATA)


def card(ctx, apid):
    return next(p for p in site(ctx)['perApid'] if p['apid'] == apid)


def rnd(x, d):
    """round half away from zero on the decimal value (as the site's toFixed/round would display it)"""
    return float(f'{x:.{d}f}')


def sig(computed, text, item='', note=''):
    """the site's 'm.mme-k' figure (e.g. '0.85e-3', '1.15e-3'): same digits after rounding"""
    m = re.match(r'([-+]?\d*\.?\d+)e([-+]?\d+)', text.replace('−', '-'))
    mant, ex = m.group(1), int(m.group(2))
    d = len(mant.split('.')[1]) if '.' in mant else 0
    ok = abs(round(computed / 10 ** ex, d) - float(mant)) < 0.5 * 10 ** -d + 1e-12
    return expect(ok, f'{computed / 10 ** ex:.{d + 2}f}e{ex}', text, note, item)


# ================================================================== FRAMES AND PACKETS
@tclaim('apid.chain', S_FR, 'The packet log is the frames of the capture: frames.bin -> VC0 -> packets = spp.csv and the APID files',
        quotes=[(PAGE, 'here the 25 data streams of the spp.csv packet log, plus the idle stream 0x7FF , are decoded'),
                (PAGE, 'Decoded from BatchDrake/ASignInSpace APID artifacts'),
                (README, 'Every claim is recomputed and adversarially re-verified against the raw packet log.')])
def _(ctx):
    fr, v, pk = frames(ctx), vc0(ctx), packets(ctx)
    enc = _path(ctx, 'SPP/artifacts/encap_001.bin').read_bytes()
    rows = csv_rows(ctx)
    nonidle = P(ctx)
    same_csv = len(rows) == len(nonidle) and all(a == r['apid'] and ln == r['len'] and d == r['data']
                                                 for (_, a, ln, d), r in zip(rows, nonidle))
    mc = fr['mc']
    out = [expect(fr['n'] == 6591 and fr['rest'] == 0, f"{fr['n']} frames, {fr['rest']} B left over", '6591 x 1115 B',
                  item='frames.bin'),
           expect_eq(fecf_ok(ctx), fr['n'], item='frame CRC (FECF) valid', note='CRC-16-CCITT over each frame'),
           expect_eq(int(np.sum(((mc[1:] - mc[:-1]) % 256) == 1)), fr['n'] - 1, item='master-channel counter continuous'),
           expect(v['lost'] == 0, f"{v['lost']} lost VC0 frames", 0, item='VC0 frame counter continuous'),
           expect(v['buf'] == enc, f"rebuilt VC0 {len(v['buf'])} B, encap_001.bin {len(enc)} B, identical: {v['buf'] == enc}",
                  'encap_001.bin', item='VC0 rebuilt from frames = encap_001.bin'),
           expect(pk['tail'] <= 6 + 1103, f"{len(pk['offs'])} packets; the last {pk['tail']} bytes start a packet the capture cuts off",
                  'whole packets', item='packet parse'),
           expect(same_csv, f'{len(rows)} CSV rows vs {len(nonidle)} non-idle packets, identical: {same_csv}', 'spp.csv',
                  item='spp.csv = non-idle packets (order, APID, length, bytes)')]
    # packet error control: CRC-16 over primary header + data field minus its last two bytes
    pec = [binascii.crc_hqx(bytes(r['hdr']) + bytes(r['data'][:-2]), 0xFFFF) == u(r['data'][-2:])
           for r in nonidle if r['sec']]
    out.append(expect(all(pec), f'{sum(pec)}/{len(pec)} packets with a PUS header have a valid PEC', 'intact',
                      item='packet CRC (PEC)'))
    # APID/*.bin: per-APID data fields, the 10-byte PUS header stripped (apidextract.c)
    files = sorted(_path(ctx, 'APID_Streams/artifacts/APID').glob('apid_*.bin'))
    exp = collections.defaultdict(bytearray)
    buf = v['buf']
    for o, ln, a, s in zip(pk['offs'], pk['lens'], pk['apid'], pk['sec']):
        d = buf[int(o) + 6:int(o) + 6 + int(ln)]
        exp[int(a)] += d[10:] if s and ln >= 10 else d
    bad = [f.name for f in files if f.read_bytes() != bytes(exp[int(f.name[5:9], 16)])]
    out.append(expect(not bad and len(files) == len(exp), f'{len(files)} files, {len(files) - len(bad)} identical to the rebuilt streams',
                      f'{len(exp)} APIDs', item='APID/*.bin = per-APID payloads'))
    return out


@tclaim('apid.counts', S_FR, '13 494 packets on 25 data APIDs, plus 229 230 idle packets on APID 0x7FF (26 streams)',
        quotes=[(PAGE, "stat('25 + idle','APID streams')"),
                (PAGE, 'every numeric claim recomputed from the 13 494-packet log (+ the 0x7FF idle stream)'),
                (PAGE, 'All 25 data APIDs + the idle APID 0x7FF.'),
                (DATA, '"packets": 13494'),
                (README, 'telemetry session — 13 494 packets across 25 APIDs (application process IDs), plus 229 230 idle-fill packets on APID 0x7FF.'),
                (INDEX, "The file itself was reassembled from the orbiter's downlink — 13 494 telemetry packets across 25 APIDs (plus 229 230 idle-fill packets on APID 0x7FF)"),
                (INDEX, 'The full ESA/TGO telemetry session — 13 494 packets across 25 APIDs plus the idle stream, each claim re-verified.')])
def _(ctx):
    pk = packets(ctx)
    nonidle = P(ctx)
    apids = sorted({r['apid'] for r in nonidle})
    il = pk['lens'][pk['idle']]
    out = [expect_eq(len(nonidle), 13494, item='non-idle packets (frames.bin route)'),
           expect_eq(len(apids), 25, item='data APIDs'),
           expect_eq(len(pk['idle']), 229230, item='idle packets, APID 0x7FF'),
           expect(set(il.tolist()) == {8}, f'idle data fields: {sorted(set(il.tolist()))} B', '8 B each', item='idle packet size'),
           expect_eq(len(apids) + 1, 26, item='streams incl. idle'),
           expect_eq(len(csv_rows(ctx)), 13494, item='spp.csv rows'),
           expect_eq(site(ctx)['session']['packets'], len(nonidle), item='$.session.packets')]
    out.append(expect(0x7FF not in {a for _, a, _, _ in csv_rows(ctx)}, 'no 0x7FF row in spp.csv', 'idle from encap_001.bin',
                      item='the idle stream is not in spp.csv'))
    return out


@tclaim('apid.apid-counts', S_FR, 'Packets per APID ($.apidCounts), recomputed',
        quotes=[(DATA, '"apidCounts": {"0000": 118, "0012": 5403')])
def _(ctx):
    c = collections.Counter(r['apid'] for r in P(ctx))
    ac = site(ctx)['apidCounts']
    out = [expect_eq(c.get(int(k, 16), 0), v, item=f'0x{k}') for k, v in ac.items()]
    out.append(expect_eq(sorted(int(k, 16) for k in ac), sorted(c), item='same APID set'))
    return out


@tclaim('apid.cards', S_FR, 'One card per stream: the 25 data APIDs and 0x7FF',
        quotes=[(PAGE, 'All 25 data APIDs + the idle APID 0x7FF.'), (PAGE, 'Per-APID field-level decode')])
def _(ctx):
    cards = [int(p['apid'], 16) for p in site(ctx)['perApid']]
    data = sorted({r['apid'] for r in P(ctx)})
    return [expect_eq(len(cards), 26, item='cards'), expect_eq(sorted(cards), data + [0x7FF], item='card APIDs')]


@tclaim('apid.only-0x17', S_FR, 'The hidden picture is only in APID 0x17',
        quotes=[(PAGE, 'The hidden picture is only in APID 0x17 ;')])
def _(ctx):
    msg = ctx.message()
    probes = {msg[i:i + 8] for i in range(0, len(msg) - 8, 4) if sum(1 for b in msg[i:i + 8] if b) >= 3}
    streams = collections.defaultdict(bytearray)
    for r in P(ctx):
        if r['apid'] != 0x17:
            streams[r['apid']] += r['data']
    streams[0x7FF] = bytearray(b''.join(idle_words(ctx)))
    hits = {f'0x{a:03x}': sum(1 for p_ in probes if p_ in bytes(s)) for a, s in streams.items()}
    found = {k: v for k, v in hits.items() if v}
    in17 = sum(1 for p_ in probes if p_ in b''.join(d['data'] for d in dumps(ctx)))
    return [expect(not found, f'{len(probes)} 8-byte windows of binaire.bin (>= 3 non-zero bytes) found in no other APID'
                   + (f'; found in {found}' if found else ''), 'only in 0x17', item='other APIDs and the idle stream'),
            expect_eq(in17, len(probes), item='all present in the 0x17 dump data')]


@claim('apid.views', S_FR, 'The views the README lists exist on the page',
       quotes=[(README, '- **Views:** packet timeline, memory-dump choreography (addresses climb 0 → 8212 = `binaire.bin`), telecommand acks, an interactive attitude/quaternion reconstruction (drag to orbit, sun-lit panels, boresight trail), and the memory map.')])
def _(ctx):
    src = ctx.src(PAGE)
    need = {'packet timeline': 'id="timeline"', 'dump choreography': 'id="dumps"', 'telecommand acks': 'id="tcs"', 'attitude view': 'id="att"',
            'drag to orbit': "addEventListener('pointerdown'", 'sun-lit panels': 'id="tgSun"', 'boresight trail': 'id="tgTrail"',
            'quaternion chart': 'id="qchart"', 'memory map': 'id="memmap"'}
    return [expect(v in src, 'present' if v in src else 'missing', k, item=k) for k, v in need.items()]


@claim('apid.embedded', S_FR, 'The page embeds the session as base64 (identical to apid_viz_data.json) and has no export',
       quotes=[(README, 'The pages embed their data (the message and the telemetry session, as base64)'),
               (README, '- **Exports:** none; the decoded session is in `apid_viz_data.json`.')])
def _(ctx):
    m = re.search(r'<script[^>]*id=["\']apiddata["\'][^>]*>(.*?)</script>', ctx.src(PAGE), re.S)
    emb = json.loads(base64.b64decode(re.sub(r'\s+', '', m.group(1))).decode('utf-8')) if m else None
    code = re.sub(r'<script[^>]*id=["\']apiddata["\'][^>]*>.*?</script>', '', ctx.src(PAGE), flags=re.S)
    exports = [k for k in ('download=', 'createObjectURL', 'new Blob', 'toDataURL', '.click()') if k in code]
    fetches = [k for k in ('fetch(', 'XMLHttpRequest') if k in code]
    return [expect(emb == site(ctx), 'embedded block decoded and compared', 'identical to apid_viz_data.json', item='embedded data'),
            expect(not exports, exports or 'no download code', 'no export', item='exports'),
            expect(not fetches, fetches or 'no fetch', 'data embedded, nothing fetched', item='no fetch')]


# ================================================================== SESSION, TIMELINE, UPLINK
@tclaim('apid.session', S_SES, 'Session: OBT 227049675.8 to 227051916.8, 2241 s = 37.4 min',
        quotes=[(PAGE, 'the 37-minute session'), (PAGE, "stat('~37 min','session')"),
                (DATA, '"session": {"t0": 227049675, "tmin": 0.8, "tmax": 2241.8, "span": 2241'),
                (DATA, 'Timeline anchors: OBT span 227,049,676-227,051,917 s (37.4 min).')])
def _(ctx):
    t = np.array([r['t'] for r in P(ctx)])
    s = site(ctx)['session']
    a, b = t.min(), t.max()
    return [expect_rounds_to(a - T0, '0.8', item='$.session.tmin'), expect_rounds_to(b - T0, '2241.8', item='$.session.tmax'),
            expect_rounds_to(b - a, '2241', item='$.session.span (s)'), expect_eq(s['t0'], math.floor(a), item='$.session.t0 = floor(first OBT)'),
            expect_rounds_to(a, '227049676', item='headline: first OBT'), expect_rounds_to(b, '227051917', item='headline: last OBT'),
            expect_rounds_to((b - a) / 60, '37.4', item='minutes (headline)'), expect_rounds_to((b - a) / 60, '37', item='~37 min')]


@tclaim('apid.timeline', S_SES, 'The packet timeline: every packet in 15-s bins ($.timeline), per stream',
        quotes=[(PAGE, 'Every packet, binned to 15 s .'), (DATA, '"binSec": 15')])
def _(ctx):
    sd = site(ctx)
    maj = sd['majors']
    t1 = t_first(ctx)
    tl = collections.defaultdict(collections.Counter)
    for r in P(ctx):
        k = int(math.floor((r['t'] - t1) / sd['binSec'] + 1e-9))
        key = f"{r['apid']:04x}"
        tl[k][key if key in maj else 'other'] += 1
    mine = [{'t': sd['binSec'] * k, **{m: tl[k].get(m, 0) for m in maj + ['other']}} for k in range(len(sd['timeline']))]
    diff = [i for i, (a, b) in enumerate(zip(mine, sd['timeline'])) if a != b]
    total = sum(sum(b.get(m, 0) for m in maj + ['other']) for b in sd['timeline'])
    return [expect(not diff and max(tl) < len(sd['timeline']), f'{len(sd["timeline"])} bins, {len(diff)} differ',
                   'recomputed bins', 'bins counted from the first packet, OBT 227049675.8', item='$.timeline'),
            expect_eq(total, 13494, item='packets in the timeline')]


@tclaim('apid.dump-window', S_SES, 'The dump window: 1800 dumps at 1 Hz (30 min), housekeeping on both sides of it',
        quotes=[(PAGE, 'The message-dump window (APID 0x17, 1 Hz for 30 min) is the tall amber band; housekeeping runs continuously around it.'),
                (PAGE, '1800 memory dumps, 1 Hz'), (PAGE, "stat('1800','memory dumps')"), (DATA, '"dumpTotal": 1800'),
                (PAGE, "address ↑ ('+D.dumpTotal+' dumps → 8212 B)")])
def _(ctx):
    D = dumps(ctx)
    td = np.array([d['t'] for d in D])
    dtd = np.diff(td)
    hk = [r['t'] for r in P(ctx) if r['svc'] == 3]
    return [expect_eq(len(D), 1800, item='dump packets'),
            expect(np.all(np.abs(dtd - 1) < 1e-4), f'{int(np.sum(np.abs(dtd - 1) < 1e-4))}/{len(dtd)} intervals = 1.000 s', '1 Hz', item='cadence'),
            expect_rounds_to((td[-1] - td[0] + 1) / 60, '30', item='window (min)'),
            expect(min(hk) < td[0] and max(hk) > td[-1], f'HK from {min(hk) - td[0]:.0f} s to +{max(hk) - td[-1]:.0f} s around the window',
                   'before and after', item='housekeeping around it')]


@tclaim('apid.uplink', S_SES, '1834 telecommands on 4 TC APIDs (1801/24/7/2), zero failure acks',
        quotes=[(PAGE, '1834 telecommands, zero failures'), (PAGE, "stat('1834','telecommands')"),
                (DATA, 'Full uplink reconstruction, verified: 1834 TCs across 4 TC APIDs (1801 to 0x01a, 24 to 0x0ba, 7 to 0x15a, 2 to 0x2fa) with ZERO failure acks'),
                (PAGE, 'the 2 anomalous 0x2fa commands sit off the scheduler grid')])
def _(ctx):
    T = tcs(ctx)
    per = collections.Counter(a for a, _ in T)
    A_ = acks(ctx)
    fails = sum(1 for a in A_ if a['sub'] in (2, 4, 6, 8))
    pairs = {(a['apid'], a['tc_apid']) for a in A_}
    off = [a for a in A_ if not on_grid(a['t'])]
    return [expect_eq(len(T), 1834, item='distinct TCs'),
            expect_eq({f'0x{k:03x}': v for k, v in sorted(per.items())}, {'0x01a': 1801, '0x0ba': 24, '0x15a': 7, '0x2fa': 2}, item='per TC APID'),
            expect_eq(fails, 0, item='failure acks (1,2)/(1,4)/(1,6)/(1,8)'),
            expect_eq(sorted(pairs), [(0x12, 0x1A), (0xB2, 0xBA), (0x152, 0x15A), (0x2F2, 0x2FA)], item='ack APID -> TC APID'),
            expect(len(off) == 4 and {a['tc_apid'] for a in off} == {0x2FA}, f'{len(off)} acks off the 0.1-s grid, all for 0x2fa',
                   '0x2fa off grid', item='off-grid acks')]


@tclaim('apid.tcs-array', S_SES, 'The TC lanes ($.tcs): every accept time and target, recomputed',
        quotes=[(PAGE, "Every command's accept-ack, coloured by target.")])
def _(ctx):
    t1 = t_first(ctx)
    mine = sorted((round(v[1] - t1, 1), f'0x{a:03x}') for (a, s), v in tcs(ctx).items())
    st = sorted((x[0], x[1]) for x in site(ctx)['tcs'])
    return expect(mine == st, f'{len(mine)} accepts, {sum(1 for a, b in zip(mine, st) if a != b)} differ', f'{len(st)} entries',
                  'times counted from the first packet, OBT 227049675.8')


@tclaim('apid.0012', S_SES, '0x012: 1801 TC(6,5)-like dump commands, full ack triplets, 1.000-s metronome, seq 476 set-up',
        quotes=[(DATA, '1801 TCs, every one with a FULL success triplet (1,1)+(1,3)+(1,7); zero failures. Seqs = [476] + one contiguous block 7147..8946.'),
                (DATA, 'EXACT 1.000 s cadence (1799/1799 deltas), accept t / start t+0.200 s / complete t+0.200 s (start->complete = 0.0000 for all 1800)'),
                (DATA, 'each TM(6,6) dump on 0017 emitted at the TC complete time'),
                (DATA, 'Seq 476 = setup command, all three acks at the IDENTICAL OBT 227049983.200, 0.3 s before the first block TC — chronologically first uplink ack of the session'),
                (DATA, 'suggested by event tail 01 06 05 (interpretation)'),
                (DATA, 'the 1800-dump train is a 1.000-s metronome with deterministic +0.200-s execution'),
                (DATA, 'setup TC seq 476 triple-acked 0.3 s before the train'),
                (PAGE, 'The dense amber column = the 1800-dump metronome'),
                (DATA, 'TC verification acks for the memory-dump command stream to TC APID 0x01a — the metronome of the whole session'),
                (DATA, 'proven (timing/counts); seq-476-is-TC(6,5) = interpretation')])
def _(ctx):
    T = tcs(ctx)
    blk = sorted((s, v) for (a, s), v in T.items() if a == 0x1A)
    seqs = [s for s, _ in blk]
    main = [(s, v) for s, v in blk if s != 476]
    acc = np.array([v[1] for _, v in main])
    st = np.array([v[3] for _, v in main])
    co = np.array([v[7] for _, v in main])
    s476 = T[(0x1A, 476)]
    td = np.array([d['t'] for d in dumps(ctx)])
    allack = min(a['t'] for a in acks(ctx))
    ev = {bytes(pl(r, 0, 7)).hex() for r in sel(ctx, 0x16)}
    return [expect(all(set(v) == {1, 3, 7} for _, v in blk) and len(blk) == 1801, f'{len(blk)} TCs, all with (1,1)+(1,3)+(1,7)',
                   '1801 full triplets', item='triplets'),
            expect(seqs[0] == 476 and seqs[1:] == list(range(7147, 8947)), f'[{seqs[0]}] + {seqs[1]}..{seqs[-1]} ({len(seqs) - 1})',
                   '[476] + 7147..8946', item='sequence counts'),
            expect_eq(int(np.sum(np.abs(np.diff(acc) - 1) < 1e-4)), 1799, item='1.000-s accept deltas'),
            expect(np.allclose(st - acc, 0.2, atol=1e-4), f'start - accept in [{(st - acc).min():.4f}, {(st - acc).max():.4f}]', '+0.200 s', item='start'),
            expect(np.all(co == st), f'complete - start = {np.unique(co - st)}', '0.0000 for all 1800', item='complete'),
            expect(np.allclose(td, co, atol=1e-4), 'every 0x017 dump at its TC complete time', 'at complete time', item='dump time'),
            expect(len(set(s476.values())) == 1, f'seq 476: {sorted(s476)} at {set(round(x, 4) for x in s476.values())}', 'identical OBT', item='seq 476 acks'),
            expect_rounds_to(s476[1], '227049983.200', item='seq 476 OBT'),
            expect_rounds_to(acc[0] - s476[1], '0.3', item='seq 476 before the first block TC (s)'),
            expect(s476[1] == allack, f'first service-1 ack of the session at {allack:.4f}', 'seq 476 first', item='first uplink ack'),
            expect(all(h[-6:] in ('010605', '000605') for h in ev), f'0x016 payload tails {sorted(h[-6:] for h in ev)}', '01 06 05',
                   item='event tail'),
            INFO('TC(6,5) is inferred: telecommands are not in the downlink; the TM(6,6) responses and the 06 05 event tail point to it',
                 item='TC(6,5) reading')]


@tclaim('apid.0016', S_SES, '0x016: two event variants x 1800, (start, dump, complete) at one OBT, 1.000 s apart',
        quotes=[(DATA, 'Exactly TWO payload variants, 1800 each: phase=01 (start) and phase=00 (complete).'),
                (DATA, 'Merged 0016/0017 stream is a perfect (event01, dump, event00) x1800 pattern — regex fullmatch; all three packets of each triple share the SAME OBT; triples 1.000 s apart (1799/1799).'),
                (DATA, 'Tail 06 05 = PUS service 6 subservice 5 (dump memory)'),
                (PAGE, 'Choreography per dump: event(start) · dump · event(complete) — identical on-board times, ×1800.'),
                (DATA, 'a perfect event-dump-event triple at identical OBTs'),
                (PAGE, 'event(complete) — identical on-board times, ×1800.')])
def _(ctx):
    E = sel(ctx, 0x16)
    var = collections.Counter(bytes(pl(r, 0, 7)).hex() for r in E)
    seq = ''.join('S' if r['apid'] == 0x16 and pl(r, 4, 1)[0] == 1 else 'C' if r['apid'] == 0x16 else 'D'
                  for r in P(ctx) if r['apid'] in (0x16, 0x17))
    groups = [P_ for P_ in re.finditer('SDC', seq)]
    rows = [r for r in P(ctx) if r['apid'] in (0x16, 0x17)]
    same = all(rows[3 * k]['t'] == rows[3 * k + 1]['t'] == rows[3 * k + 2]['t'] for k in range(len(rows) // 3))
    tt = np.array([rows[3 * k]['t'] for k in range(len(rows) // 3)])
    return [expect_eq(sorted(var.values()), [1800, 1800], note=str(dict(var)), item='two variants x 1800'),
            expect(re.fullmatch('(SDC){1800}', seq) is not None, f'(start, dump, complete) x {len(groups)}', 'x1800 fullmatch', item='pattern'),
            expect(same, 'each triple at one OBT', 'SAME OBT', item='shared OBT'),
            expect_eq(int(np.sum(np.abs(np.diff(tt) - 1) < 1e-4)), 1799, item='triples 1.000 s apart'),
            expect(all(h[-4:] == '0605' for h in var), 'payload tail 06 05', '06 05', item='tail')]


@tclaim('apid.0017', S_SES, '0x017: contiguous 0..8212 dumps rebuild binaire.bin, each at its TC complete time (accept + 0.2 s), 1 Hz',
        quotes=[(DATA, 'Addresses strictly contiguous 0..8212 (addr[i]+len[i]==addr[i+1] for all 1799 pairs); reassembled 8212 B == binaire.bin exactly. Each dump emitted at its TC\'s complete time (accept+0.2 s), 1 Hz.'),
                (DATA, 'THE hidden ASIS message — memory dump reports (already fully decoded by community; verified here byte-for-byte)')])
def _(ctx):
    D = dumps(ctx)
    pairs = sum(1 for a, b in zip(D, D[1:]) if a['addr'] + a['n'] == b['addr'])
    T = tcs(ctx)
    acc = np.array(sorted(v[1] for (a, s), v in T.items() if a == 0x1A and s != 476))
    td = np.array([d['t'] for d in D])
    return [expect_eq(pairs, 1799, item='addr[i]+len[i] == addr[i+1]'),
            expect(D[0]['addr'] == 0 and D[-1]['addr'] + D[-1]['n'] == 8212, f"{D[0]['addr']}..{D[-1]['addr'] + D[-1]['n']}", '0..8212', item='range'),
            expect(b''.join(d['data'] for d in D) == ctx.message(), 'reassembly == binaire.bin', 'exactly', item='binaire.bin'),
            expect(np.allclose(td - acc, 0.2, atol=1e-4), f'dump - accept in [{(td - acc).min():.4f}, {(td - acc).max():.4f}] s', '+0.2 s', item='timing')]


@tclaim('apid.00b2', S_SES, '0x0b2: TCs 2445..2468 to 0x0ba, 8 bursts of 3 (1.0 s then 2.5 s), all inside the dump train',
        quotes=[(DATA, 'Seqs contiguous 2445..2468, zero failures.'),
                (DATA, 'Arrive as 8 bursts of 3 (intra-burst deltas 1.0 s then 2.5 s), ALL during the dump train (after dumps #36/#95/#678/#756/#1056/#1164/#1721/#1786); bursts pair into 4 two-phase operations (intra-pair gap 55.9-104.2 s, inter-pair 296.5-578.8 s)'),
                (DATA, 'TC verification acks for auxiliary device commands to TC APID 0x0ba')])
def _(ctx):
    T = tcs(ctx)
    L = sorted((s, v) for (a, s), v in T.items() if a == 0xBA)
    acc = [v[1] for _, v in L]
    td = np.array([d['t'] for d in dumps(ctx)])
    bursts = [acc[3 * k:3 * k + 3] for k in range(8)]
    deltas = {(round(b[1] - b[0], 1), round(b[2] - b[1], 1)) for b in bursts}
    after = [int(np.searchsorted(td, b[0])) for b in bursts]
    intra = [bursts[2 * k + 1][0] - bursts[2 * k][2] for k in range(4)]
    inter = [bursts[2 * k + 2][0] - bursts[2 * k + 1][2] for k in range(3)]
    return [expect_eq([s for s, _ in L], list(range(2445, 2469)), item='seqs'),
            expect(len(acc) == 24 and deltas == {(1.0, 2.5)}, f'{len(acc)} TCs, burst deltas {deltas}', '8 x 3, 1.0 s then 2.5 s', item='bursts'),
            expect(td[0] < acc[0] and acc[-1] < td[-1], f'{acc[0] - td[0]:.1f} s after the first dump .. {td[-1] - acc[-1]:.1f} s before the last',
                   'during the train', item='inside the dump train'),
            expect_eq(after, [36, 95, 678, 756, 1056, 1164, 1721, 1786], item='after dump #'),
            expect(rnd(min(intra), 1) == 55.9 and rnd(max(intra), 1) == 104.2, [round(x, 1) for x in intra], '55.9-104.2', item='intra-pair gaps (s)'),
            expect(rnd(min(inter), 1) == 296.5 and rnd(max(inter), 1) == 578.8, [round(x, 1) for x in inter], '296.5-578.8', item='inter-pair gaps (s)')]


@tclaim('apid.0152', S_SES, '0x152/0x15b: 7 device-access TCs in two clusters, each answered by a TM(2,130) at the TC complete time',
        quotes=[(DATA, 'Two clusters during dumps #913-#1138 (accepts 227050896.1/898.1/899.1 and 227051073.1/1078.1/1106.1/1121.1).'),
                (DATA, 'Exact 1:1 with the 7 TM(2,130) on 015b: each report at TC accept+0.200 s = the TC COMPLETE time (the (1,3) start ack shares the accept OBT'),
                (DATA, 'TC verification acks for 7 device-access commands to TC APID 0x15a'),
                (DATA, 'Device access reports answering the 7 TCs to 0x15a')])
def _(ctx):
    T = tcs(ctx)
    L = sorted((s, v) for (a, s), v in T.items() if a == 0x15A)
    acc = [v[1] for _, v in L]
    td = np.array([d['t'] for d in dumps(ctx)])
    rep = sorted(r['t'] for r in sel(ctx, 0x15B))
    return [expect_eq([round(x, 1) for x in acc], [227050896.1, 227050898.1, 227050899.1, 227051073.1, 227051078.1, 227051106.1, 227051121.1], item='accepts'),
            expect_eq([int(np.searchsorted(td, acc[0])), int(np.searchsorted(td, acc[-1]))], [913, 1138], item='during dumps #'),
            expect(len(rep) == 7 and all(abs(r - v[7]) < 1e-4 and abs(r - v[1] - 0.2) < 1e-4 for r, (_, v) in zip(rep, L)),
                   f'{len(rep)} TM(2,130), each at complete = accept + 0.200 s', '1:1 at complete', item='reports'),
            expect(all(v[3] == v[1] for _, v in L), '(1,3) start ack at the accept OBT for all 7', 'shares accept OBT', item='start ack'),
            expect(all(r['svc'] == 2 and r['sub'] == 130 for r in sel(ctx, 0x15B)), 'TM(2,130)', 'TM(2,130)', item='service')]


@tclaim('apid.015b', S_SES, "0x15b: the seven register reads are '@PMMTMM'",
        quotes=[(DATA, "Data byte sequence in time order: 0x40, 0x50, 0x4d, 0x4d, 0x54, 0x4d, 0x4d = ASCII '@','P','M','M','T','M','M' (0x4d x4)"),
                (DATA, "TM(2,130) register readout '@PMMTMM' on 015b"),
                (DATA, "Reads like polling one status register: two state changes then 'M' (nominal/ready?) confirmed 4x — meaning open.")])
def _(ctx):
    b = bytes(r['data'][17] for r in sorted(sel(ctx, 0x15B), key=lambda r: r['t']))
    return [expect_eq(b.decode('latin1'), '@PMMTMM', item='data bytes'), expect_eq(b.count(b'M'), 4, item="'M' x4"),
            INFO('register meaning not decidable from the data', item='polling one status register')]


@tclaim('apid.02f2', S_SES, '0x2f2: the 2 commands to 0x2fa — accept+complete acks only, off the 0.1-s grid; destination IDs',
        quotes=[(DATA, 'TM(1,1)/(1,7) ONLY (no (1,3) start ack — unique in the session)'),
                (DATA, 'TC1 accept 227050722.9708, complete +0.53 ms; TC2 accept 227050727.9681, complete +55.5 ms; accepts 5.00 s apart, sent after dump #740.'),
                (DATA, 'fine fractions .9708/.9713/.9682/.0237 vs all other 5496 acks on the 0.1-s grid'),
                (DATA, '0x02 is used by every non-dump command (00b2 72/72, 0152 21/21, 02f2 4/4, 0012 seq476 3/3); only the dump block (0012 acks, 0017 dumps) uses 0x04.'),
                (DATA, 'the 2 anomalous 0x2fa TCs use a reduced ack mask (accept+complete) and off-grid timestamps'),
                (DATA, 'TC verification acks for the 2 anomalous commands to TC APID 0x2fa — a different ack mask and off-grid timing')])
def _(ctx):
    T = tcs(ctx)
    L = sorted((s, v) for (a, s), v in T.items() if a == 0x2FA)
    (s1, v1), (s2, v2) = L
    masks = collections.Counter(tuple(sorted(v)) for (a, s), v in T.items())
    td = np.array([d['t'] for d in dumps(ctx)])
    A_ = acks(ctx)
    others = [a for a in A_ if a['apid'] != 0x2F2]
    fr = sorted(f'{a["t"] % 1:.4f}'[1:] for a in A_ if a['apid'] == 0x2F2)
    dest = lambda apid, cond=lambda a: True: collections.Counter(a['dest'] for a in A_ if a['apid'] == apid and cond(a))
    out = [expect(set(v1) == set(v2) == {1, 7} and masks[(1, 7)] == 2, f'0x2fa masks {sorted(v1)}; (1,7)-only TCs in the session: {masks[(1, 7)]}',
                  'only these two', item='ack mask'),
           expect_rounds_to(v1[1], '227050722.9708', item='TC1 accept'),
           expect_rounds_to((v1[7] - v1[1]) * 1000, '0.53', item='TC1 complete after (ms)'),
           expect_rounds_to((v2[7] - v2[1]) * 1000, '55.5', item='TC2 complete after (ms)'),
           expect_rounds_to(v2[1] - v1[1], '5.00', item='accepts apart (s)'),
           expect_eq(int(np.searchsorted(td, v1[1])), 740, item='after dump #'),
           expect_eq(fr, ['.0237', '.9682', '.9708', '.9713'], item='fine fractions'),
           expect(len(others) == 5496 and all(on_grid(a['t']) for a in others), f'{len(others)} other acks, all on the 0.1-s grid', '5496', item='other acks'),
           expect_eq([dict(dest(0xB2)), dict(dest(0x152)), dict(dest(0x2F2)), dict(dest(0x12, lambda a: a['tc_seq'] == 476)),
                      dict(dest(0x12, lambda a: a['tc_seq'] != 476)), dict(collections.Counter(d['dest'] for d in dumps(ctx)))],
                     [{2: 72}, {2: 21}, {2: 4}, {2: 3}, {4: 5400}, {4: 1800}], item='destination IDs')]
    tc2 = v2[1]
    r2 = rnd(tc2, 4)
    out.append(WARN(f'{tc2:.6f} (fine 63449/65536) rounds to .9682', '227050727.9681',
                    'the same card writes .9682 in its list of fractions: .9681 is truncated, not rounded', item='TC2 accept')
               if abs(r2 - 227050727.9681) > 1e-6 else PASS(f'{tc2:.6f}', '227050727.9681', item='TC2 accept'))
    return out


# ================================================================== MEMORY DUMPS
@tclaim('apid.reassembly', S_MEM, 'binaire.bin rebuilt byte for byte from the 0x17 dumps of the downlink (0 -> 8212, no gap, no overlap)',
        quotes=[(INDEX, 'the memory dumps climbing contiguously 0 → 8212 to rebuild binaire.bin byte-for-byte'),
                (README, 'memory-dump choreography (addresses climb 0 → 8212 = `binaire.bin`)'),
                (PAGE, 'addresses climb contiguously 0 → 8212 , reassembling binaire.bin byte-for-byte.'),
                (PAGE, "stat('8212 B','→ binaire.bin')"),
                (DATA, 'reassembled 8212 B == binaire.bin exactly')])
def _(ctx):
    msg = ctx.message()
    out = []
    # route 1: frames.bin -> VC0 -> packets (the dumps() table)
    D = dumps(ctx)
    cov = np.zeros(8212, int)
    for d in D:
        cov[d['addr']:d['addr'] + d['n']] += 1
    img = bytearray(8212)
    for d in D:
        img[d['addr']:d['addr'] + d['n']] = d['data']
    out.append(expect(np.all(cov == 1), f'every byte 0..8211 written exactly once (min {cov.min()}, max {cov.max()})', 'no gap, no overlap', item='coverage'))
    out.append(expect(all(b['addr'] > a['addr'] for a, b in zip(D, D[1:])), 'addresses strictly increasing in time order', 'climbing', item='order'))
    out.append(expect(bytes(img) == msg, f'{len(img)} B, {sum(1 for a, b in zip(img, msg) if a != b)} bytes differ', 'binaire.bin', item='frames.bin route'))
    # route 2: the community packet log
    csv17 = [d for _, a, _, d in csv_rows(ctx) if a == 0x17]
    img2 = bytearray(8212)
    for d in csv17:
        n = u(d[15:19])
        img2[u(d[11:15]):u(d[11:15]) + n] = d[19:19 + n]
    out.append(expect(bytes(img2) == msg, f'{len(csv17)} rows', 'binaire.bin', item='spp.csv route'))
    # route 3: the per-APID stream file (10-byte PUS header stripped: memory ID, address, length, data, checksum, PEC)
    raw17 = _path(ctx, 'APID_Streams/artifacts/APID/apid_0017.bin').read_bytes()
    p, img3, k = 0, bytearray(8212), 0
    while p + 9 <= len(raw17):
        n = u(raw17[p + 5:p + 9])
        img3[u(raw17[p + 1:p + 5]):u(raw17[p + 1:p + 5]) + n] = raw17[p + 9:p + 9 + n]
        p += 9 + n + 4
        k += 1
    out.append(expect(bytes(img3) == msg and p == len(raw17), f'{k} records, {len(raw17)} B consumed', 'binaire.bin', item='APID/apid_0017.bin route'))
    h = hashlib.sha256(bytes(img)).hexdigest()
    out.append(expect(h.startswith('3239ac27') and h.endswith('7c589984'), h[:8] + '…' + h[-8:], '3239ac27…7c589984 (README)', item='SHA-256 of the rebuilt file'))
    return out


@tclaim('apid.dump-reads', S_MEM, 'Dumps are 4 or 8 bytes: 1547 short + 253 long, read from memory ID 0x06 at base 0x0000',
        quotes=[(PAGE, 'dumps 4 or 8 bytes'), (PAGE, " long (8B) + 1547 short (4B)."), (PAGE, 'The 1800 dumps read memory ID 0x06 from base address 0x0000 .'),
                (DATA, '"nShort": 1547, "nLong": 253'), (DATA, '"long": 253, "short": 1547'), (DATA, '"memid": 6')])
def _(ctx):
    D = dumps(ctx)
    n = collections.Counter(d['n'] for d in D)
    return [expect_eq(dict(sorted(n.items())), {4: 1547, 8: 253}, item='lengths'),
            expect_eq(sorted({d['mem'] for d in D}), [6], item='memory ID'),
            expect_eq(D[0]['addr'], 0, item='base address')]


@tclaim('apid.dumps-array', S_MEM, 'The dump plot ($.dumps): every 6th dump with its time, address and length (amber = 8 B)',
        quotes=[(PAGE, 'Amber = long (8 B) dumps.'), (DATA, '"dumps": [[307.9, 0, 4]')])
def _(ctx):
    D = dumps(ctx)
    t1 = t_first(ctx)
    sd = site(ctx)['dumps']
    byaddr = {d['addr']: (i, d) for i, d in enumerate(D)}
    bad = [x for x in sd if x[1] not in byaddr or rnd(byaddr[x[1]][1]['t'] - t1, 1) != x[0] or byaddr[x[1]][1]['n'] != x[2]]
    idx = [byaddr[x[1]][0] for x in sd if x[1] in byaddr]
    return [expect(not bad, f'{len(sd)} points, {len(bad)} differ', 'recomputed (time from the first packet, address, length)', item='$.dumps'),
            expect_eq(sorted(set(np.diff(idx).tolist())), [6], item='every 6th dump')]


@tclaim('apid.memmap', S_MEM, 'The dumped region is exactly 0x0000-0x2014: 4-aligned reads, 8-byte reads not 8-aligned (124/253 = 49 %), one linear sweep',
        quotes=[(PAGE, 'The dump stops exactly at 8212 B (0x2014) — no gaps, no overlaps, no safety-margin bytes; the region was dumped exactly.'),
                (PAGE, 'Message at logical address zero, region 0x0000–0x2014 (8212 B), one contiguous sweep in strict address order.'),
                (PAGE, 'Every read is 4-byte aligned; 8-byte reads are two 32-bit words (NOT 8-aligned)'),
                (DATA, 'Every read is 4-byte aligned and the 8-byte reads are two 32-bit words (49% at addr%8=4) => 32-bit memory'),
                (DATA, 'region 0x0000-0x2014 (8212 B), dumped as a strictly linear address sweep that stops exactly at 0x2014 (no gaps/overlaps/margin bytes)'),
                (DATA, '"header": [0, 10], "body": [10, 8202], "footer": [8202, 8212], "base": "0x00000000", "end": "0x2014"'),
                (DATA, '"align": 4, "linear": true, "longNot8": 124'),
                (PAGE, "image body (8192 B)"),
                (PAGE, 'Is there anything beyond the 8212-byte message?'),
                (PAGE, 'The map is the full dumped region: the framed message sits at a clean 0x0000–0x2014 with the header')])
def _(ctx):
    D = dumps(ctx)
    longs = [d for d in D if d['n'] == 8]
    k4 = sum(1 for d in longs if d['addr'] % 8 == 4)
    end = D[-1]['addr'] + D[-1]['n']
    return [expect_eq(f'0x{end:04x}', '0x2014', item='end address'), expect_eq(end, 8212, item='bytes'),
            expect(all(d['addr'] % 4 == 0 for d in D), 'all start addresses 4-aligned', 'align 4', item='alignment'),
            expect_eq(k4, 124, item='8-byte reads at addr % 8 = 4'), expect_rounds_to(100 * k4 / len(longs), '49', item='% of long reads'),
            expect(len(ctx.message()) == end and ctx.message()[:10] == bytes.fromhex('ffff0690284144884488'),
                   '8212 B = 10 header + 8192 body + 10 footer', 'header [0,10], body [10,8202], footer [8202,8212]', item='regions'),
            INFO('"32-bit word-addressable memory, not a 64-bit bus" is an inference from the alignment', item='memory width'),
            INFO('no byte beyond 0x2014 was read, so the data show where the dump stops, not what memory holds beyond it', item='beyond 0x2014')]


@tclaim('apid.iso16', S_MEM, 'The 2-byte trailer of every dump is the ISO-16 checksum over the data bytes only: 1800/1800',
        quotes=[(PAGE, 'The 2-byte trailer is the ECSS ISO-16 checksum over the data bytes only — validates 100% of 1800 dumps'),
                (DATA, 'the 2-byte trailer is the ECSS ISO-16 checksum over the data, validating 100%'),
                (DATA, '"isoOk": true')])
def _(ctx):
    D = dumps(ctx)
    a = sum(iso16(d['data']) == d['ck'] for d in D)
    b = sum(iso16_verify(d['data'] + d['ck']) for d in D)
    c = sum(iso16(d['head'] + d['data']) == d['ck'] for d in D)
    return [expect_eq(a, 1800, item='checksum recomputed over the data'), expect_eq(b, 1800, item='second method: sums over data + checksum = 0 mod 255'),
            expect_eq(c, 0, item='over memory ID + address + length + data (should not match)')]


@tclaim('apid.community-95', S_MEM, "'community had ~95%' (ISO checksum) and the short/long order as an open question: located in the community README",
        quotes=[(PAGE, '(community had ~95%)'), (DATA, '(community had ~95%)'),
                (PAGE, 'The community flagged the order of short (4-byte) vs long (8-byte) memory-dump reads as unexplained.'),
                (DATA, 'Community open question tested'),
                (PAGE, 'Answering an open question: is the 4B/8B order a hidden channel?')])
def _(ctx):
    p = ctx.raw / 'APID_Streams/analysis/README.md'
    if not p.exists():
        return SKIP('community README not found')
    t = p.read_text(encoding='utf-8', errors='replace')
    a = 'achieving around a 95% accuracy rate' in t
    b = 'the chosen order of short vs long packets' in t
    return [expect(a, 'community README: "reverse engineering an algorithm achieving around a 95% accuracy rate"', '~95%', item='ISO checksum'),
            expect(b, 'community README: "further understand the potential meaning of the chosen order of short vs long packets"', 'open question',
                   item='short/long order')]


@tclaim('apid.row-straddle', S_MEM, '8-byte reads ignore the 32-byte image rows: 56 of 253 straddle a row',
        quotes=[(PAGE, "8-byte reads cluster on denser memory and ignore the image’s 32-byte row grid (56/253 straddle a row)"),
                (DATA, '"straddleRows": 56')])
def _(ctx):
    longs = [d for d in dumps(ctx) if d['n'] == 8]
    s = sum(1 for d in longs if (d['addr'] - 10) // 32 != (d['addr'] + 7 - 10) // 32)
    return [expect_eq(s, 56, note='image rows of 32 B start at byte 10 (after the header)', item='straddling reads'),
            expect_eq(len(longs), 253, item='long reads')]


@tclaim('apid.shortlong', S_MEM, 'Short/long order: long reads 1.26x denser per byte (0.098 vs 0.078), 67 % vs 85 % all-zero, r ~ 0.17, 2.5x only per read',
        quotes=[(PAGE, '1.26× denser per byte'), (PAGE, 'consistent with local data density but only weakly (correlation r≈0.17)'),
                (PAGE, 'denser (0.098 vs 0.078 set-bits/byte); the oft-quoted 2.5× is a per-read figure (8B vs 4B).'),
                (PAGE, 'the long-read density edge is 1.26x/byte, not 2.5x'),
                (DATA, 'the 8-byte reads land on richer memory (per-byte density 1.26x: 0.098 vs 0.078 set-bits/byte; 67% vs 85% all-zero), consistent with local data density but only weakly (correlation r~0.17)'),
                (DATA, '"perByte": 1.26, "perRead": 2.5, "longDens": 0.098, "shortDens": 0.078, "corr": 0.17'),
                (DATA, '"longAllZeroPct": 67, "shortAllZeroPct": 85, "longCoversMsgPct": 29'),
                (PAGE, 'Each of the 1800 dumps is one bar below ( short / long ), in address order.')])
def _(ctx):
    D = dumps(ctx)
    pop = lambda x: sum(bin(b).count('1') for b in x)
    L = [d['data'] for d in D if d['n'] == 8]
    S = [d['data'] for d in D if d['n'] == 4]
    dl, ds = sum(map(pop, L)) / (8 * len(L)), sum(map(pop, S)) / (4 * len(S))
    isl = np.array([1 if d['n'] == 8 else 0 for d in D])
    nzb = np.array([sum(1 for b in d['data'] if b) for d in D])
    r = float(np.corrcoef(isl, nzb)[0, 1])
    r_any = float(np.corrcoef(isl, [1 if any(d['data']) else 0 for d in D])[0, 1])
    r_pop = float(np.corrcoef(isl, [pop(d['data']) for d in D])[0, 1])
    msg = ctx.message()
    seq = [1 if d['n'] == 8 else 0 for d in D]
    return [expect_rounds_to(dl / ds, '1.26', item='per-byte ratio'), expect_rounds_to(dl, '0.098', item='long set-bits/byte'),
            expect_rounds_to(ds, '0.078', item='short set-bits/byte'),
            expect_rounds_to((sum(map(pop, L)) / len(L)) / (sum(map(pop, S)) / len(S)), '2.5', item='per-read ratio'),
            expect_rounds_to(100 * sum(1 for x in L if not any(x)) / len(L), '67', item='long all-zero %'),
            expect_rounds_to(100 * sum(1 for x in S if not any(x)) / len(S), '85', item='short all-zero %'),
            expect_rounds_to(r, '0.17', note=f'corr(is-long, non-zero bytes in the read); the measure is not stated: read non-zero gives {r_any:.3f}, '
                                             f'set bits {r_pop:.3f}', item='correlation'),
            expect_rounds_to(100 * sum(map(pop, L)) / pop(msg), '29', item='$.slchan.longCoversMsgPct (share of set bits in long reads)'),
            expect_eq(seq, site(ctx)['slchan']['seq'], item='$.slchan.seq (the bar sequence)')]


@tclaim('apid.shortlong-entropy', S_MEM, 'Short/long sequence: entropy 0.584 b; message zlib 10 %; sequence zlib 12.8 %',
        quotes=[(PAGE, "$('sl-zip').textContent=(sc.msgZlib||10)+'%'"), (DATA, '"entropy": 0.584, "zlibPct": 12.8'), (DATA, '"msgZlib": 10'),
                (PAGE, 'Entropy b (message zlib')])
def _(ctx):
    seq = site(ctx)['slchan']['seq']
    p = sum(seq) / len(seq)
    H = -(p * math.log2(p) + (1 - p) * math.log2(1 - p))
    H014 = -(0.14 * math.log2(0.14) + 0.86 * math.log2(0.86))
    out = []
    out.append(PASS(round(H, 4), '0.584') if rnd(H, 3) == 0.584 else
               WARN(round(H, 4), '0.584', f'H(253/1800) = {H:.4f} -> 0.586; 0.584 is H(0.14) = {H014:.4f}, i.e. computed from p rounded to 0.14',
                    item='binary entropy of the long/short sequence'))
    out.append(expect_rounds_to(100 * len(zlib.compress(ctx.message(), 9)) / len(ctx.message()), '10', item='zlib -9 of binaire.bin (%)'))
    out.append(expect_rounds_to(100 * len(zlib.compress(bytes(seq), 9)) / len(seq), '12.8', item='zlib -9 of the sequence as bytes (%)'))
    return out


@tclaim('apid.memmap-bins', S_MEM, 'Memory-map bars: 411 bins of 20 B, bar height = local density, cyan tick = an 8-byte read',
        quotes=[(PAGE, 'Bar height = local data density; cyan tick = an 8-byte read.'), (DATA, '"N": 8212'), (DATA, '"binsz": 20')])
def _(ctx):
    mm = site(ctx)['memmap']
    msg = ctx.message()
    pop = np.unpackbits(np.frombuffer(msg, np.uint8)).reshape(-1, 8).sum(1)
    sb = np.array([b[0] for b in mm['bins']])
    s8 = np.array([b[1] for b in mm['bins']])
    w = 8212 / len(sb)
    idx = np.minimum((np.arange(8212) / w).astype(int), len(sb) - 1)
    dens = np.bincount(idx, weights=pop, minlength=len(sb)) / (8 * np.bincount(idx, minlength=len(sb)))
    exact = int(sum(1 for a, b in zip(dens, sb) if round(float(a), 4) == b))
    h8 = np.zeros(len(sb), int)
    for d in dumps(ctx):
        if d['n'] == 8:
            for a in range(d['addr'], d['addr'] + 8):
                h8[min(int(a / w), len(sb) - 1)] = 1
    r = float(np.corrcoef(sb, dens)[0, 1])
    return [expect_eq(len(sb), math.ceil(8212 / mm['binsz']), item='bins'),
            expect(r > 0.85, f'r = {r:.3f} with a recomputed popcount density; {exact}/{len(sb)} bins equal to 4 decimals', 'local density',
                   'the exact binning rule of the page is not reproduced; the bars follow the data', item='bar heights'),
            expect(abs(int(s8.sum()) - int(h8.sum())) <= 0.1 * h8.sum(), f'{int(s8.sum())} ticked bins vs {int(h8.sum())} bins touched by an 8-byte read',
                   'one tick per 8-byte read region', item='cyan ticks')]


# ================================================================== ATTITUDE
@tclaim('apid.quat', S_ATT, '0x0b3/0xaa: 561 scalar-first unit quaternions, |q| = 1 +/- 3.6e-8, |q|^2 in [0.99999993, 1.00000006]',
        quotes=[(PAGE, 'Decoded from 00b3/SID 0xaa — a scalar-first unit quaternion (|q| = 1 ± 3.6·10⁻⁸, 561 samples).'),
                (PAGE, 'Norm verified to 7·10⁻⁸'),
                (DATA, 'Attitude: |q|^2 in [0.99999993,1.00000006] for all 561 pkts'),
                (DATA, 'scalar-first attitude quaternion (unit norm to 3.6e-8, 561 samples)'),
                (DATA, 'AOCS reconstructed rigorously (community only had raw hex)')])
def _(ctx):
    a = attitude(ctx)
    p = ctx.raw / 'APID_Streams/analysis/README.md'
    ctext = p.read_text(encoding='utf-8', errors='replace').lower() if p.exists() else ''
    community = INFO('the community analysis README never mentions a quaternion, attitude or 0xb3 decode' if ctext and not any(
        k in ctext for k in ('quaternion', 'attitude', '0xb3', '0x0b3', 'aocs')) else 'community README not conclusive', item='community')
    Q, W, t = a['Q'], a['W'], a['t']
    n2 = (Q ** 2).sum(1)
    sq = np.array(site(ctx)['quat'])
    om, sl = kin_rates(Q, t, 'central')
    res_first = float(np.sqrt(((om - W[sl]) ** 2).mean()))
    Qs = np.roll(Q, 1, axis=1)          # read the same four floats as scalar-last
    om2, _ = kin_rates(Qs, t, 'central')
    res_last = float(np.sqrt(((om2 - W[sl]) ** 2).mean()))
    return [expect_eq(len(Q), 561, item='samples'), sig(float(np.abs(np.sqrt(n2) - 1).max()), '3.6e-8', item='max ||q| - 1|'),
            expect(rnd(n2.min(), 8) == 0.99999993 and rnd(n2.max(), 8) == 1.00000006, f'[{n2.min():.8f}, {n2.max():.8f}]', '[0.99999993, 1.00000006]', item='|q|^2 range'),
            expect(float(np.abs(n2 - 1).max()) < 7.5e-8, f'{np.abs(n2 - 1).max():.1e}', '7e-8', item='norm verified to 7e-8 (|q|^2)'),
            expect(np.abs(sq[:, 1:] - Q).max() < 5.1e-7 and np.abs(sq[:, 0] - (t - T0)).max() < 0.05,
                   f'max |dq| {np.abs(sq[:, 1:] - Q).max():.1e}', '$.quat', item='$.quat = decoded quaternions'),
            expect(np.abs(np.array(site(ctx)['att']['quatT']) - (t - t[0])).max() < 0.05, f'{len(t)} sample times from the first', '$.att.quatT',
                   item='$.att.quatT'),
            expect(res_first < 1e-4 < res_last, f'kinematic residual {res_first:.1e} rad/s as scalar-first, {res_last:.1e} as scalar-last',
                   'scalar-first', item='scalar-first (kinematic test)'), community]


@tclaim('apid.slew', S_ATT, 'A 148.1-deg path (131.7 deg net) in 2240 s at 0.066 deg/s: not an inertial hold',
        quotes=[(PAGE, 'it is a 148°-path multi-axis re-orientation (131.7° net) at 0.066 °/s, not an inertial hold.'),
                (DATA, 'spacecraft rotated 148.10 deg over 2240 s, |omega| 0.85e-3..1.49e-3 rad/s mean 1.15e-3 (0.066 deg/s)'),
                (DATA, 'a 148-degree-PATH MULTI-axis re-orientation (131.7 deg net, rotation-axis wobble 25 deg) at 0.066 deg/s - NOT an inertial hold'),
                (DATA, '"slewPath": 148.1, "totalRot": 131.7, "rateMean": 0.0661, "rateSd": 0.0121, "rateMin": 0.0484, "rateMax": 0.0852'),
                (PAGE, 'the AOCS is a multi-axis slew, not an inertial hold')])
def _(ctx):
    a = attitude(ctx)
    st, rates = a['steps'], a['rates']          # exact step angles: 2 atan2(|v|, w), insensitive to |q| != 1
    Q, t = a['Q'], a['t']
    st_acos = np.array([2 * math.degrees(math.acos(min(1.0, abs(qmul(qconj(Q[i]), Q[i + 1])[0])))) for i in range(len(Q) - 1)])
    r_acos = st_acos / np.diff(t)               # 2 acos(w) on the unnormalised float32 quaternions
    rad = lambda x: float(np.radians(x))
    why = 'the site\'s figure is 2·acos(w) on the unnormalised float32 quaternions ({:.6g}); with normalised ones (or 2·atan2(|v|, w)) it is {:.6g}'

    def fig(exact, noisy, text, item, f=lambda v, s: expect_rounds_to(v, s)):
        r = f(exact, text)
        if r.status == 'PASS':
            r.item = item
            return r
        r2 = f(noisy, text)
        if r2.status == 'PASS':
            return WARN(r.computed, text, why.format(noisy, exact), item=item)
        m = re.match(r'[-+]?\d*\.(\d+)(?:e([-+]?\d+))?', text)
        unit = 10 ** -len(m.group(1)) * (10 ** int(m.group(2)) if m.group(2) else 1)
        c = parse_number(text)
        if min(abs(exact - c), abs(noisy - c)) <= 1.01 * unit:
            return WARN(r.computed, text, f'within one unit of the last digit: {noisy:.4g} (2·acos on unnormalised quaternions), '
                                          f'{exact:.4g} (exact)', item=item)
        r.item = item
        return r
    cum = np.concatenate([[0], np.cumsum(st_acos)])
    sc = np.array(site(ctx)['att']['cum'])
    ok_cum = all(abs(rnd(cum[4 * k], 1) - v) < 1e-9 and abs((t[4 * k] - t[0]) - tt) < 0.05 for k, (tt, v) in enumerate(sc))
    exact_cum = np.concatenate([[0], np.cumsum(st)])
    dev = max(abs(exact_cum[4 * k] - v) for k, (tt, v) in enumerate(sc))
    return [fig(st.sum(), st_acos.sum(), '148.10', 'path (deg)'), expect_rounds_to(st.sum(), '148.1', item='path, 1 decimal ($.att.slewPath)'),
            expect_rounds_to(a['net'], '131.7', item='net rotation (deg)'), expect_rounds_to(t[-1] - t[0], '2240', item='duration (s)'),
            expect_rounds_to(rates.mean(), '0.0661', item='mean rate (deg/s)'), fig(rates.std(), r_acos.std(), '0.0121', 'rate sd'),
            fig(rates.min(), r_acos.min(), '0.0484', 'rate min'), fig(rates.max(), r_acos.max(), '0.0852', 'rate max'),
            fig(rad(rates.min()), rad(r_acos.min()), '0.85e-3', '|omega| min (rad/s)', lambda v, s: sig(v, s)),
            fig(rad(rates.max()), rad(r_acos.max()), '1.49e-3', '|omega| max (rad/s)', lambda v, s: sig(v, s)),
            sig(rad(rates.mean()), '1.15e-3', item='|omega| mean (rad/s)'),
            expect(ok_cum and dev < 0.1, f'{len(sc)} points equal the 2·acos cumulative path; the exact one differs by <= {dev:.3f} deg',
                   'cumulative path every 16 s', item='$.att.cum')]


@tclaim('apid.wobble', S_ATT, 'Rotation-axis wobble 25 deg (multi-axis); body axes wander 35-71 deg inertially (no Earth-track); mean slew axis',
        quotes=[(PAGE, 'rotation-axis wobble 25° ⇒ multi-axis manoeuvre'),
                (DATA, 'no arcsec pointing lock and no Earth-track (body-axis inertial wobble 35-71 deg)'),
                (DATA, '"slewAxis": [0.777, -0.601, 0.188], "slewWobble": 25.3')])
def _(ctx):
    a = attitude(ctx)
    ax = a['axes_b']
    m = ax.mean(0)
    m /= np.linalg.norm(m)
    wob = np.degrees(np.arccos(np.clip(ax @ m, -1, 1)))
    R = a['R']
    body = []
    for k in range(3):
        v = R[:, :, k]
        mm = v.mean(0) / np.linalg.norm(v.mean(0))
        body.append(float(np.degrees(np.arccos(np.clip(v @ mm, -1, 1))).max()))
    xe = [angle(R[i][:, 0], a['earth'][min(i // 3, len(a['earth']) - 1)]) for i in range(len(R))]
    return [expect_eq([rnd(x, 3) for x in m], site(ctx)['att']['slewAxis'], note='mean of the per-step rotation axes (body frame)', item='slew axis'),
            expect_rounds_to(float(wob.mean()), '25.3', note='mean angle of the per-step axes to their mean', item='axis wobble (deg)'),
            expect(rnd(min(body), 0) == 35 and rnd(max(body), 0) == 71, [round(x, 1) for x in body], '35-71',
                   'largest angle of body X, Y, Z from their mean inertial direction', item='body-axis wobble (deg)'),
            expect(max(xe) - min(xe) > 30, f'+X to Earth {min(xe):.0f}..{max(xe):.0f} deg', 'no Earth-track', item='no Earth-track')]


@tclaim('apid.rates', S_ATT, 'Telemetered body rates @42/46/50 match omega = 2 conj(q) qdot: RMS residual 2-7e-5 rad/s per axis, a few % of ~1.2e-3',
        quotes=[(DATA, 'Rates verified kinematically: omega = 2*conj(q)*qdot matches @42/46/50 with RMS residual 2-7e-5 rad/s per axis (depends on the differencing scheme) vs signal ~1.2e-3.'),
                (DATA, 'body rates cross-checked kinematically (residual 2-7e-5 rad/s per axis, depending on the differencing scheme: a few % of the rate)'),
                (PAGE, 'body rates cross-checked kinematically (ω = 2·q̄·q̇)')])
def _(ctx):
    a = attitude(ctx)
    Q, W, t = a['Q'], a['W'], a['t']
    om_c, sl = kin_rates(Q, t, 'central')
    rc = np.sqrt(((om_c - W[sl]) ** 2).mean(0))
    om_f, _ = kin_rates(Q, t, 'forward')
    rf = np.sqrt(((om_f - (W[:-1] + W[1:]) / 2) ** 2).mean(0))
    allr = np.concatenate([rc, rf])
    sigl = float(np.linalg.norm(W, axis=1).mean())
    # the same central scheme on the raw series, where one sample pair has q -> -q
    Qr = Q
    raw_c = np.array([2 * qmul(qconj(Qr[i]), (Qr[i + 1] - Qr[i - 1]) / (t[i + 1] - t[i - 1]))[1:] for i in range(1, len(Qr) - 1)])
    rr = np.sqrt(((raw_c - W[1:-1]) ** 2).mean(0))
    fmt = lambda v: '/'.join(f'{x * 1e5:.1f}' for x in v)
    txt = f'central {fmt(rc)}, midpoint {fmt(rf)} (x1e-5 rad/s, sign-continuous series)'
    ok = 1.5e-5 <= allr.min() and allr.max() < 7.5e-5
    res = PASS(txt, '2-7e-5', item='RMS residual per axis (two schemes)') if ok and allr.max() > 6.5e-5 else \
        WARN(txt, '2-7e-5', f'reproduced as {allr.min() * 1e5:.1f}-{allr.max() * 1e5:.1f}e-5; the 7e-5 end ({fmt(rr)} with the central scheme) '
                            'comes from one q -> -q sign flip (samples 89/90) left in the series', item='RMS residual per axis (two schemes)') \
        if allr.min() > 1e-5 and allr.max() < 7.5e-5 else FAIL(txt, '2-7e-5', item='RMS residual per axis (two schemes)')
    return [res, sig(sigl, '1.2e-3', item='signal |omega| (rad/s)'),
            expect(0.01 < allr.min() / sigl and allr.max() / sigl < 0.07, f'{100 * allr.min() / sigl:.1f}-{100 * allr.max() / sigl:.1f} %', 'a few %', item='relative')]


@tclaim('apid.sun', S_ATT, 'The Sun is telemetered as a constant inertial vector [0.894, -0.397, -0.206] (drift < 0.012 deg); its angle to +Y goes 76 -> 40 -> 56 deg',
        quotes=[(DATA, 'Sun vector (const inertial [0.894,-0.397,-0.206], drift <0.012 deg)'),
                (DATA, 'Sun vector (const inertial [0.894,-0.397,-0.206], drift'),
                (PAGE, 'the Sun (proven inertial direction) stays fixed while its angle to the model\'s wing axis (+Y) goes 76° → 40° → 56°'),
                (PAGE, 'const SUN=norm([0.894,-0.397,-0.206]);'),
                (DATA, '"sunAngleMin": 39.6, "sunAngleMax": 76, "sun": [0.894, -0.397, -0.206]'),
                (PAGE, "Sun angle to wing axis (+Y) = '+sun.toFixed(0)+'° ('+D.att.sunAngleMin+'–'+D.att.sunAngleMax+'° over session)'"),
                (PAGE, 'the cyan trail is the swept path of the +X boresight')])
def _(ctx):
    a = attitude(ctx)
    att = site(ctx)['att']
    sun = a['sun']
    drift = max(angle(s, sun[0]) for s in sun)
    s0 = np.array(att['sun']) / np.linalg.norm(att['sun'])
    R = a['R']
    inc = np.array([angle(R[i][:, 1], s0) for i in range(len(R))])
    trace = np.array(att['trace'])
    i_min = int(np.argmin(inc))
    return [expect(np.abs(sun - np.array(att['sun'])).max() < 6e-4, f'0xab @19/23/27: first {np.round(sun[0], 4)}, last {np.round(sun[-1], 4)}',
                   '[0.894, -0.397, -0.206]', item='Sun vector (0xab)'),
            expect(drift < 0.012, f'{drift:.4f} deg over {len(sun)} samples', '< 0.012 deg', item='drift'),
            expect(np.abs(np.round(inc, 1) - np.array(att['sunInc'])).max() <= 0.11, f'max |diff| {np.abs(inc - np.array(att["sunInc"])).max():.3f} deg',
                   '$.att.sunInc', 'angle between the Sun and body +Y, the wing axis of the drawn model', item='$.att.sunInc'),
            expect(rnd(inc[0], 0) == 76 and rnd(inc.min(), 0) == 40 and rnd(inc[-1], 0) == 56, f'{inc[0]:.1f} -> {inc.min():.1f} -> {inc[-1]:.1f}',
                   '76 -> 40 -> 56', item='angle to +Y'),
            expect_rounds_to(float(inc.min()), '39.6', item='sunAngleMin'), expect_rounds_to(float(inc.max()), '76', item='sunAngleMax'),
            expect(0 < i_min < len(inc) - 1, f'minimum at sample {i_min}', 'mid-session minimum', item='shape'),
            expect(np.abs(trace - R[:, :, 0]).max() < 6e-5, f'max |diff| {np.abs(trace - R[:, :, 0]).max():.1e}', '$.att.trace',
                   'body +X in the inertial frame', item='boresight trail')]


@tclaim('apid.sa-angle', S_ATT, 'The array angle f32@16 (= -f32@20, 555/561 bit-exact) is the Sun azimuth about body Z',
        quotes=[(DATA, 'proven geometrically via the solar-array angle formula (max diff 7.2e-4 rad, f20==-f16 bit-exact 555/561)'),
                (PAGE, 'the telemetered array angle shows the real arrays turning about body Z to face the Sun')])
def _(ctx):
    a = attitude(ctx)
    S = a['S']
    b16 = [bytes(pl(r, 16, 4)) for r in S]
    b20 = [bytes(pl(r, 20, 4)) for r in S]
    exact = sum(1 for x, y in zip(b16, b20) if y == bytes([x[0] ^ 0x80]) + x[1:])
    f16 = F32(S, 16)
    R = a['R']
    sun_i = np.array([[np.interp(tt, a['t_ab'], a['sun'][:, k]) for k in range(3)] for tt in a['t']])
    sb = np.einsum('nji,nj->ni', R, sun_i)
    d_tm = float(np.abs(np.angle(np.exp(1j * (f16 - np.arctan2(sb[:, 1], -sb[:, 0]))))).max())
    s0 = np.array(site(ctx)['att']['sun']) / np.linalg.norm(site(ctx)['att']['sun'])
    sb0 = np.einsum('nji,j->ni', R, s0)
    d_site = float(np.abs(np.angle(np.exp(1j * (f16 - np.arctan2(sb0[:, 1], -sb0[:, 0]))))).max())
    out = [expect_eq(exact, 555, item='f20 == -f16 bit-exact')]
    ok = max(d_tm, d_site) < 1e-3
    out.append(WARN(f'{d_tm:.1e} rad (telemetered Sun), {d_site:.1e} rad (the 3-decimal vector)', '7.2e-4 rad',
                    'the formula holds (atan2(s_y, -s_x) in the body frame); the stated maximum difference does not reproduce: it is smaller',
                    item='max diff') if ok and abs(max(d_tm, d_site) - 7.2e-4) > 0.5e-4 else
               expect(ok, f'{d_tm:.1e} / {d_site:.1e} rad', '7.2e-4 rad', item='max diff'))
    return out


@tclaim('apid.earth', S_ATT, 'Earth vector [0.530, -0.767, -0.362] at 31.41 deg from the Sun = the Mars-view Sun-Earth separation on 2023-05-24',
        quotes=[(DATA, 'Earth vector [0.530,-0.767,-0.362] plausible (31.41 deg to Sun ~ Mars-view Sun-Earth separation on 2023-05-24) = HGA target')])
def _(ctx):
    a = attitude(ctx)
    e, s = a['earth'], a['sun']
    sep = np.array([angle(x, y) for x, y in zip(e, s)])
    jd = jd_of(dt.datetime(2023, 5, 24, 19))
    m, em = helio('mars', jd), helio('em', jd)
    eph = angle(-m, em - m)
    return [expect(np.abs(e - np.array([0.530, -0.767, -0.362])).max() < 1e-3, f'0xab @7/11/15: first {np.round(e[0], 4)}, last {np.round(e[-1], 4)}',
                   '[0.530, -0.767, -0.362]', item='Earth vector (0xab)'),
            expect_rounds_to(float(sep.mean()), '31.41', item='angle to the Sun (deg)'),
            expect_close(eph, 31.41, abs_tol=0.05, note='Sun-Earth angle seen from Mars, JPL approximate elements, 2023-05-24 19:00 UTC', item='ephemeris'),
            INFO('"= HGA target" is an interpretation', item='HGA')]


@tclaim('apid.errq', S_ATT, 'Pointing error quaternion = identity within 28.6 arcsec',
        quotes=[(DATA, 'Pointing control: error quaternion = identity within 28.6 arcsec (fine 3-axis wheel control).')])
def _(ctx):
    S = sel(ctx, 0xB3, 0x32)
    Q = np.array([[f32(pl(r, 29 + 4 * k, 4)) for k in range(4)] for r in S])
    ang = 2 * np.arctan2(np.linalg.norm(Q[:, 1:], axis=1), np.abs(Q[:, 0])) * ARCSEC
    return [expect(np.abs(np.linalg.norm(Q, axis=1) - 1).max() < 1e-6, 'unit quaternions', 'quaternion', note='0x0b3 sid 0x32 @29..@41', item='field'),
            expect_rounds_to(float(ang.max()), '28.6', item='largest rotation from identity (arcsec)')]


@tclaim('apid.dcm', S_ATT, 'Alignment: a nominal DCM with a 22.5-deg cant and a calibrated copy at 22.148 deg',
        quotes=[(DATA, 'Alignment: nominal DCM with exact 22.5 deg cant vs calibrated 22.148 deg copy (star tracker/IMU mounting, strong).')])
def _(ctx):
    r = sel(ctx, 0xB3, 0x3C)[0]
    M1 = np.array([f32(pl(r, 4 + 4 * k, 4)) for k in range(9)]).reshape(3, 3)
    M2 = np.array([f32(pl(r, 40 + 4 * k, 4)) for k in range(9)]).reshape(3, 3)
    c1 = math.degrees(math.atan2(M1[0, 2], M1[0, 1]))
    c1b = math.degrees(math.acos(M1[0, 1]))
    c2 = math.degrees(math.atan2(M2[0, 2], M2[0, 1]))
    same = len({bytes(pl(x, 4, 72)) for x in sel(ctx, 0xB3, 0x3C)}) == 1
    e1, e2 = np.abs(M1 @ M1.T - np.eye(3)).max(), np.abs(M2 @ M2.T - np.eye(3)).max()
    out = [expect(e1 < 1e-6 and e2 < 5e-4, f'orthonormal to {e1:.0e} and {e2:.0e} (det {np.linalg.det(M1):.6f}, {np.linalg.det(M2):.6f})',
                  'two DCMs', note='0x0b3 sid 0x3c @4 (nominal) and @40 (calibrated)', item='matrices'),
           expect_rounds_to(c2, '22.148', item='calibrated cant (deg)'),
           expect(same, 'constant in all 38 reports', 'configuration', item='static')]
    exact = abs(c1 - 22.5) < 1e-4
    out.append(PASS(round(c1, 4), '22.5', item='nominal cant') if exact else
               WARN(f'{c1:.4f} deg (atan2), {c1b:.4f} deg (acos); stored cos/sin 0.923912/0.382605 vs cos/sin 22.5 = 0.923880/0.382683',
                    'exact 22.5 deg', '22.5 to 0.01 deg, but not exact: the stored nominal cant is 22.495 deg (18 arcsec short)', item='nominal cant'))
    return out


@tclaim('apid.b3-sids', S_ATT, "0x0b3's 11 SIDs and their periods (4 s, 12 s, 60 s x 5, 600 s x 4)",
        quotes=[(DATA, 'TM(3,25) sids 0xaa(4s)/0xab(12s)/0x30/0x32/0x3c/0xb2/0xb3(60s)/0x34/0x3d/0x3e/0x3f(600s)')])
def _(ctx):
    S = sel(ctx, 0xB3)
    per = {}
    for sid in sorted({r['sid'] for r in S}):
        tt = times(sel(ctx, 0xB3, sid))
        per[sid] = round(float(np.median(np.diff(tt))))
    exp = {0xAA: 4, 0xAB: 12, 0x30: 60, 0x32: 60, 0x3C: 60, 0xB2: 60, 0xB3: 60, 0x34: 600, 0x3D: 600, 0x3E: 600, 0x3F: 600}
    return [expect_eq({f'0x{k:02x}': v for k, v in per.items()}, {f'0x{k:02x}': v for k, v in sorted(exp.items())}, item='SIDs and periods (s)'),
            expect(all(r['svc'] == 3 and r['sub'] == 25 for r in S), 'TM(3,25)', 'TM(3,25)', item='service')]


@tclaim('apid.b3-more', S_ATT, '0x0b3 extras: a 4-channel group (27.4-65.3, = 260-620 rpm), deg channels @119/127/131, an accelerating integrator 0 -> -0.87, more unit structures',
        quotes=[(DATA, 'Unidentified: 4-channel group 27.4-65.3 (wheel speeds 260-620 rpm vs temps), deg channels @119/127/131, accelerating integrators 0 -> -0.87.'),
                (DATA, "sids 0x3d/0x3e@381/0x3f/0x34 hold additional (consistent) unit structures"),
                (DATA, 'quaternions, rates, Sun/Earth vectors, alignment matrices')])
def _(ctx):
    AA, AB = sel(ctx, 0xB3, 0xAA), sel(ctx, 0xB3, 0xAB)
    g = {o: F32(AA, o) for o in (119, 123, 127, 131)}
    v = g[123]
    integ = F32(AB, 126)
    half = len(integ) // 2
    units = {}
    for sid, off in ((0x3E, 381), (0x3D, 4), (0x3F, 128), (0x34, 92)):
        q = np.array([[f32(pl(r, off + 4 * k, 4)) for k in range(4)] for r in sel(ctx, 0xB3, sid)])
        units[f'0x{sid:02x}@{off}'] = float(np.abs(np.linalg.norm(q, axis=1) - 1).max())
    return [expect(rnd(v.min(), 1) == 27.4 and rnd(v.max(), 1) == 65.3, f'0xaa f32@123 {v.min():.2f}..{v.max():.2f}', '27.4-65.3', item='4-channel group'),
            expect(abs(v.min() * 30 / math.pi - 260) < 6 and abs(v.max() * 30 / math.pi - 620) < 6,
                   f'{v.min() * 30 / math.pi:.0f}-{v.max() * 30 / math.pi:.0f} rpm if rad/s', '260-620 rpm', item='as wheel speeds'),
            expect(all(np.ptp(g[o]) > 1 and np.abs(g[o]).max() < 360 for o in (119, 127, 131)),
                   {f'@{o}': f'{g[o].min():.1f}..{g[o].max():.1f}' for o in (119, 127, 131)}, 'deg-like channels', item='@119/127/131'),
            expect(abs(integ[0]) < 1e-4 and rnd(integ[-1], 2) == -0.87 and abs(integ[-1] - integ[half]) > abs(integ[half] - integ[0]),
                   f'0xab f32@126 {integ[0]:.1e} -> {integ[half]:.3f} (mid) -> {integ[-1]:.3f}', '0 -> -0.87, accelerating', item='integrator'),
            expect(max(units.values()) < 1e-5, {k: f'{x:.0e}' for k, x in units.items()}, 'unit structures', item='other unit quaternions')]


@tclaim('apid.orbit-rate', S_ATT, '0.066 deg/s ~ the TGO 2-h orbital rate',
        quotes=[(DATA, '(0.066 deg/s) ~ TGO 2-h orbital rate => slow steered pointing, not inertial hold')])
def _(ctx):
    rate = float(attitude(ctx)['rates'].mean())
    orb = 360 / 7200
    return WARN(f'{rate:.4f} deg/s = {rate / orb:.2f} x the 2-h orbital rate ({orb:.3f} deg/s)', '~ TGO 2-h orbital rate',
                'same order only (period 1.5 h, not 2 h); "~" read loosely') if abs(rate / orb - 1) > 0.15 else \
        PASS(round(rate, 4), '~ 0.05 deg/s')


# ================================================================== THERMAL
@tclaim('apid.therm-layout', S_TH, '0x0f3: 101 channels, three blocked arrays (enable flag, raw ohm, degC), 19 reports every 120 s',
        quotes=[(PAGE, '101-channel thermistor map'),
                (PAGE, 'A full thermistor acquisition block: per channel an enable flag + raw resistance + converted °C'),
                (DATA, 'A complete 101-channel temperature system decoded (00f3): three blocked arrays (enable flags, raw ohms, converted degC)'),
                (DATA, '101-channel thermistor acquisition system with on-board NTC conversion'),
                (DATA, 'TM(3,25) sid 0x87 (959 B, n=19, 120 s)')])
def _(ctx):
    th = therm(ctx)
    S = th['rows']
    st = site(ctx)['therm']
    mine = [(int(th['EN'][0, i]), rnd(th['ENG'][0, i], 2), rnd(th['ENG'][-1, i], 2)) for i in range(101)]
    bad = [i for i, x in enumerate(st) if (x['en'], x['t0'], x['tN']) != mine[i]]
    return [expect_eq(len(S[0]['data']) - 12, 959, item='bytes'), expect_eq(len(S), 19, item='reports'),
            expect_eq(round(float(np.median(np.diff(th['t'])))), 120, item='period (s)'),
            expect(set(np.unique(th['EN'])) <= {0, 1}, f'flags {sorted(set(np.unique(th["EN"]).tolist()))}', 'enable flags', item='flags 16..116'),
            expect(np.all(th['RAW'] > 0), f'raw {th["RAW"].min():.0f}..{th["RAW"].max():.0f} ohm', 'ohm', item='raw block'),
            expect(len(st) == 101 and not bad, f'{len(bad)} of 101 channels differ', '$.therm (en, start, end)', item='$.therm')]


@tclaim('apid.therm-off', S_TH, '5 channels off (9, 19, 38, 64, 90), never toggled: 19/64 open circuit, 90 frozen at 1.18 C, 38 cold -19.0..-12.95 C',
        quotes=[(DATA, '5 channels OFF (9,19,38,64,90; no toggles): ch19/64 open-circuit, ch90 frozen at 1.18 C, ch38 genuinely cold external (-19.0..-12.95 C)'),
                (DATA, 'invalid marker raw 11507200 -> -89.816 C'), (PAGE, 'grey = disabled channel')])
def _(ctx):
    th = therm(ctx)
    EN, RAW, ENG = th['EN'], th['RAW'], th['ENG']
    off = sorted(set(np.nonzero(EN == 0)[1].tolist()))
    tog = [i for i in range(101) if len(set(EN[:, i])) > 1]
    oc = [i for i in range(101) if np.all(RAW[:, i] == 11507200.0)]
    return [expect_eq(off, [9, 19, 38, 64, 90], item='disabled'), expect_eq(tog, [], item='toggles'),
            expect(oc == [19, 64] and set(np.round(ENG[:, oc].ravel(), 3)) == {-89.816}, f'raw 11507200 on {oc} -> {sorted(set(np.round(ENG[:, oc].ravel(), 3)))}',
                   '19/64 -> -89.816 C', item='open circuit'),
            expect(np.ptp(ENG[:, 90]) == 0 and rnd(ENG[0, 90], 2) == 1.18, f'{ENG[0, 90]:.4f} constant', '1.18 C', item='ch90 frozen'),
            expect(rnd(ENG[:, 38].min(), 1) == -19.0 and rnd(ENG[:, 38].max(), 2) == -12.95, f'{ENG[:, 38].min():.3f}..{ENG[:, 38].max():.3f}', '-19.0..-12.95', item='ch38')]


@tclaim('apid.therm-curve', S_TH, 'One NTC calibration (single-beta fit 3547 K; 1919 pairs, 502 raws, 0 conflicts); ch51/56 are 1-kOhm RTDs',
        quotes=[(PAGE, 'the NTC channels share one calibration curve (β ≈ 3547 K) and ch 51/56 are 1-kΩ RTDs'),
                (DATA, 'Deterministic calibration (1919 pooled pairs, 502 unique raws, 0 conflicts; single-beta NTC fit 3547 K;'),
                (DATA, 'one session-derived NTC calibration (beta ~3547 K, 0 conflicts over 1919 pairs; the 5 disabled channels and the 2 RTD channels 51/56 left out of the fit)'),
                (DATA, 'Raw/eng perfectly anticorrelated on the NTC channels (65 at r<-0.9999, worst -0.9988); ch51/56 are ~1-kOhm RTDs (r=+1.0000, ~999 Ohm at 0 C, +3.96 Ohm/K).'),
                (DATA, '(beta ~3547 K)')])
def _(ctx):
    th = therm(ctx)
    RAW, ENG = th['RAW'], th['ENG']
    pairs = list(zip(RAW.ravel(), ENG.ravel()))
    m = collections.defaultdict(set)
    for a, b in pairs:
        m[a].add(b)
    B, R25 = single_beta(ctx)
    cors = {i: float(np.corrcoef(RAW[:, i], ENG[:, i])[0, 1]) for i in range(101) if np.ptp(RAW[:, i]) > 0 and np.ptp(ENG[:, i]) > 0}
    ntc = {i: c for i, c in cors.items() if c < 0}
    rtd = {i: c for i, c in cors.items() if c > 0}
    fits = {i: np.polyfit(ENG[:, i], RAW[:, i], 1) for i in rtd}
    return [expect_eq(len(pairs), 1919, item='pooled pairs'), expect_eq(len(m), 502, item='unique raws'),
            expect_eq(sum(1 for v in m.values() if len(v) > 1), 0, item='conflicts'),
            expect_rounds_to(B, '3547', note=f'ln R = a + B/T over 94 channels (R25 {R25:.0f} ohm)', item='single-beta fit (K)'),
            expect_eq(sum(1 for c in ntc.values() if c < -0.9999), 65, item='NTC channels at r < -0.9999'),
            expect_rounds_to(max(ntc.values()), '-0.9988', item='worst NTC r'),
            expect(sorted(rtd) == [51, 56] and min(rtd.values()) > 0.99995, {f'ch{i}': round(c, 5) for i, c in rtd.items()}, 'ch51/56 r = +1.0000', item='RTDs'),
            expect(all(rnd(f[1], 0) == 999 and rnd(f[0], 2) == 3.96 for f in fits.values()),
                   {f'ch{i}': f'{f[1]:.1f} ohm + {f[0]:.3f}/K' for i, f in fits.items()}, '~999 ohm at 0 C, +3.96 ohm/K', item='RTD line')]


@tclaim('apid.therm-census', S_TH, 'Channel means 55/23/8/7/1 + 7 hot (36.3-41.5 C); 98 varying: 49 warm / 45 cool / 4 flat; index -12 mod 101',
        quotes=[(DATA, 'Census of means: 55 ch 15-25 C, 23 ch 5-15 C, 8 ch 0-5 C, 7 <0 C, 1 25-35 C, 7 hot 36.3-41.5 C'),
                (DATA, 'of 98 varying channels 49 warm / 45 cool / 4 unchanged (end vs start) (extremes ch38 +6.07 C, ch94 -2.73 C)'),
                (DATA, 'a commutation index decrementing exactly -12 mod 101, and a 7-channel hot group at 36.3-41.5 C'),
                (PAGE, 'hot (36–41 °C)')])
def _(ctx):
    th = therm(ctx)
    ENG = th['ENG']
    means = ENG.mean(0)
    bins = collections.Counter('<0' if x < 0 else '0-5' if x < 5 else '5-15' if x < 15 else '15-25' if x < 25 else '25-35' if x < 35 else 'hot' for x in means)
    hot = [i for i in range(101) if means[i] > 35]
    lo, hi = min(ENG[:, i].min() for i in hot), max(ENG[:, i].max() for i in hot)
    vary = [i for i in range(101) if np.ptp(ENG[:, i]) > 0 and ENG[:, i].min() > -80]
    d = {i: ENG[-1, i] - ENG[0, i] for i in vary}
    idx = th['idx']
    return [expect_eq(dict(bins), {'15-25': 55, '5-15': 23, '0-5': 8, '<0': 7, '25-35': 1, 'hot': 7}, note='all 101 channels', item='census'),
            expect(rnd(lo, 1) == 36.3 and rnd(hi, 1) == 41.5 and rnd(lo, 0) == 36 and int(hi) == 41, f'{len(hot)} channels {lo:.2f}..{hi:.2f}',
                   '7 hot, 36.3-41.5 (36-41 on the legend)', item='hot group'),
            expect_eq((len(vary), sum(v > 0 for v in d.values()), sum(v < 0 for v in d.values()), sum(v == 0 for v in d.values())), (98, 49, 45, 4),
                      item='varying / warm / cool / unchanged'),
            expect(max(d, key=d.get) == 38 and rnd(d[38], 2) == 6.07 and min(d, key=d.get) == 94 and rnd(d[94], 2) == -2.73,
                   f'ch{max(d, key=d.get)} {max(d.values()):+.2f}, ch{min(d, key=d.get)} {min(d.values()):+.2f}', 'ch38 +6.07, ch94 -2.73', item='extremes'),
            expect_eq(sorted({(b - a) % 101 for a, b in zip(idx, idx[1:])}), [101 - 12], item='index step mod 101')]


@tclaim('apid.therm-readout', S_TH, "The map's range readout ('range ... °C · 5 off'), as the page computes it from $.therm",
        quotes=[(PAGE, 'const temps=ch.map(x=>x[thWhich]).filter(x=>x!=null);'), (PAGE, 'session start session end')])
def _(ctx):
    st = site(ctx)['therm']
    out = []
    for key, lab in (('t0', 'session start'), ('tN', 'session end')):
        temps = [x[key] for x in st if x[key] is not None]
        valid = [x[key] for x in st if x[key] is not None and x[key] > -80]
        out.append(WARN(f'range {min(temps):.1f} … {max(temps):.1f} °C · {sum(1 for x in st if x["en"] == 0)} off',
                        'a temperature range', f'the minimum shown is the open-circuit marker of disabled ch19/64; the valid readings span '
                        f'{min(valid):.1f} … {max(valid):.1f} °C', item=lab) if min(temps) < -80 else
                   PASS(f'{min(temps):.1f} … {max(temps):.1f}', item=lab))
    return out


# ================================================================== OTHER CARDS
@tclaim('apid.pus', S_CARD, 'Service, SIDs, sizes, counts and periods printed on the cards',
        quotes=[(DATA, 'TM(3,25) sids 0x06/0x81/0x82'), (DATA, 'TM(3,26) sid 0x81'), (DATA, 'TM(3,25) sids 0x12/0x13'), (DATA, 'TM(3,25) sid 0x03'),
                (DATA, 'TM(3,25) sid 0x01'), (DATA, 'TM(3,25), 17 SIDs (0x1c-0x2b, 0x69)'), (DATA, 'TM(3,25), 21 SIDs (0x88, 0x8b-0x9c, 0xae, 0xaf), n=4 each'),
                (DATA, 'TM(3,25) sids 0x2f (n=37) / 0x9f (n=38), 60 s'), (DATA, 'TM(3,25) sid 0x2c (85 B, n=37, 60 s)'),
                (DATA, 'TM(3,25) sid 0x18 (208 B, n=19, 120 s)'), (DATA, 'TM(3,25) sid 0x76 (596 B, n=75, 30 s)'),
                (DATA, 'TM(3,25) sid 0x75 (212 B, n=38, 60 s)'), (DATA, 'TM(3,25) sids 0x7a/0x7b (both n=74, 30 s)'),
                (DATA, 'TM(3,25) sid 0x77 (148 B, n=75, 30 s)'), (DATA, 'TM(3,25) sid 0x01 (928 B, n=37, 60 s)'),
                (DATA, '"pus": "TM(5,1)"'), (DATA, '"pus": "TM(6,6)"'), (DATA, '"pus": "TM(2,130)"'), (DATA, 'none (raw CCSDS time packets)'),
                (DATA, '"pus": "TM(1,1)/(1,3)/(1,7)"')])
def _(ctx):
    def svc(a):
        return sorted({(r['svc'], r['sub']) for r in sel(ctx, a)})

    def sids(a):
        return sorted({r['sid'] for r in sel(ctx, a)})

    def desc(a, sid):
        S = sel(ctx, a, sid)
        return (len(S[0]['data']) - 12, len(S), round(float(np.median(np.diff(times(S))))))
    rng = lambda a, b: list(range(a, b + 1))
    out = [expect_eq(svc(0x13) + [sids(0x13)], [(3, 25), [0x06, 0x81, 0x82]], item='0x013'),
           expect_eq(svc(0x18) + [sids(0x18)], [(3, 26), [0x81]], item='0x018'),
           expect_eq(svc(0x23) + [sids(0x23)], [(3, 25), [0x12, 0x13]], item='0x023'),
           expect_eq(svc(0x33) + [sids(0x33)], [(3, 25), [0x03]], item='0x033'),
           expect_eq(svc(0x43) + [sids(0x43)], [(3, 25), [0x01]], item='0x043'),
           expect_eq(sids(0x53), rng(0x1C, 0x2B) + [0x69], item='0x053: 17 SIDs'),
           expect(sids(0x63) == [0x88] + rng(0x8B, 0x9C) + [0xAE, 0xAF] and {len(sel(ctx, 0x63, s)) for s in sids(0x63)} == {4},
                  hexlist(sids(0x63)), '0x88, 0x8b-0x9c, 0xae, 0xaf, n=4 each', item='0x063: 21 SIDs'),
           expect_eq([(s, len(sel(ctx, 0xC3, s)), desc(0xC3, s)[2]) for s in sids(0xC3)], [(0x2F, 37, 60), (0x9F, 38, 60)], item='0x0c3'),
           expect_eq(desc(0xD3, 0x2C), (85, 37, 60), item='0x0d3 sid 0x2c'), expect_eq(desc(0xE3, 0x18), (208, 19, 120), item='0x0e3 sid 0x18'),
           expect_eq(desc(0x153, 0x76), (596, 75, 30), item='0x153 sid 0x76'), expect_eq(desc(0x163, 0x75), (212, 38, 60), item='0x163 sid 0x75'),
           expect_eq([(len(sel(ctx, 0x173, s)), desc(0x173, s)[2]) for s in (0x7A, 0x7B)], [(74, 30), (74, 30)], item='0x173 sids 0x7a/0x7b'),
           expect_eq(desc(0x193, 0x77), (148, 75, 30), item='0x193 sid 0x77'), expect_eq(desc(0x2F3, 0x01), (928, 37, 60), item='0x2f3 sid 0x01'),
           expect_eq([svc(0x16), svc(0x17), svc(0x15B)], [[(5, 1)], [(6, 6)], [(2, 130)]], item='0x016 / 0x017 / 0x15b'),
           expect_eq([svc(a) for a in (0x12, 0xB2, 0x152)], [[(1, 1), (1, 3), (1, 7)]] * 3, item='ack APIDs'),
           expect(all(r['sec'] == 0 for r in sel(ctx, 0)), f'{len(sel(ctx, 0))} APID-0 packets without secondary header', 'no PUS header', item='0x000')]
    return out


@tclaim('apid.0000', S_CARD, '0x000: time packets with P-field 0x2E (agency-defined epoch), OBT 227049683.98 .. 227051882.50 s',
        quotes=[(DATA, 'OBT span 227049683.98 .. 227051882.50 s (~37 min). P-field 0x2E = agency-defined epoch.'),
                (DATA, 'Spacecraft time packets (no PUS secondary header) — the session clock reference'),
                (DATA, 'The CUC epoch is agency-defined (P-field 0x2E), so the data do not name it')])
def _(ctx):
    S = sel(ctx, 0)
    pf = {r['pfield'] for r in S}
    p = next(iter(pf))
    tcid, nc, nf = (p >> 4) & 7, ((p >> 2) & 3) + 1, p & 3
    t = times(S)
    return [expect_eq(sorted(pf), [0x2E], item='P-field'),
            expect(tcid == 0b010 and nc == 4 and nf == 2 and not (p >> 7), f'time code ID {tcid:03b}, {nc} coarse + {nf} fine octets',
                   'agency-defined epoch (CCSDS 301.0 level 2)', item='P-field decoded'),
            expect_rounds_to(t.min(), '227049683.98', item='first'), expect_rounds_to(t.max(), '227051882.50', item='last'),
            expect_rounds_to((t.max() - t.min()) / 60, '37', item='~37 min')]


@tclaim('apid.0013', S_CARD, '0x013: enable table (313 entries, 292 x 0x80, 68 clear), +2 per dump counter, f32@44 jump x4 (3.9994); bytes @40/@42 constant',
        quotes=[(DATA, '0x81 = parameter enable table: 313 used entries, 292 flagged 0x80 (enabled), 68 clear.'),
                (DATA, '0x06 live fields: counter 40220->43820 = +2 per memory dump (3600 = the TM(5,1) event count), flat outside the dump train.'),
                (DATA, 'Headline field: sid 0x06 f32@44 sits ~35197-35220 then jumps ~x4 (ratio 3.9994) to 140768 between OBT ~227051092 and 227051212 and stays.'),
                (DATA, 'Bytes @40 and @42 never change: the 71->72 and 148->114 once read there are the first and third bytes of this float (0x47099401 -> 0x48097201).')])
def _(ctx):
    r81 = sel(ctx, 0x13, 0x81)[0]
    body = r81['data'][14:-2]
    ent = [body[i:i + 3] for i in range(0, len(body) - len(body) % 3, 3)]
    S6 = sel(ctx, 0x13, 0x06)
    t6 = times(S6)
    c = U(S6, 14, 2)
    td = np.array([d['t'] for d in dumps(ctx)])
    inc_ok = all(c[i + 1] - c[i] == 2 * int(np.sum((td > t6[i]) & (td <= t6[i + 1]))) for i in range(len(c) - 1))
    v = F32(S6, 44)
    j = int(np.argmax(v[1:] / v[:-1])) + 1
    b40, b42 = U(S6, 40, 1), U(S6, 42, 1)
    b44, b46 = U(S6, 44, 1), U(S6, 46, 1)
    out = [expect_eq((len(ent), sum(e[2] == 0x80 for e in ent), sum(e[2] == 0 for e in ent), sum(u(e[:2]) != 0 for e in ent)), (360, 292, 68, 313),
                     item='sid 0x81: entries / 0x80 / clear / used'),
           expect(c[0] == 40220 and c[-1] == 43820 and np.array_equal(c, U(S6, 18, 2)), f'u16@14 (= @18) {c[0]} -> {c[-1]}', '40220->43820', item='counter'),
           expect(inc_ok and c[-1] - c[0] == 3600 == len(sel(ctx, 0x16)), f'every 120-s step = 2 x dumps in it; total {c[-1] - c[0]} = {len(sel(ctx, 0x16))} TM(5,1)',
                  '+2 per dump, 3600', item='counts the dumps'),
           expect(v[:j].min() >= 35197 - 0.5 and v[:j].max() <= 35220 + 0.5, f'{v[:j].min():.0f}..{v[:j].max():.0f}', '~35197-35220', item='f32@44 before'),
           expect_rounds_to(v[j] / v[j - 1], '3.9994', item='jump ratio'), expect_eq(rnd(v[j], 0), 140768, item='after the jump'),
           expect(rnd(t6[j - 1], 0) == 227051092 and rnd(t6[j], 0) == 227051212, f'{t6[j - 1]:.1f} .. {t6[j]:.1f}', '227051092 .. 227051212', item='when'),
           expect(v[j:].min() > 140000, f'{v[j:].min():.0f}..{v[j:].max():.0f} to the end', 'stays', item='stays')]
    shifted = (b44[0], b44[-1], b46[0], b46[-1]) == (71, 72, 148, 114)
    h0, h1 = bytes(pl(S6[0], 44, 4)).hex(), bytes(pl(S6[-1], 44, 4)).hex()
    out.append(expect(shifted and len(set(b40)) == 1 and len(set(b42)) == 1 and (h0, h1) == ('47099401', '48097201'),
                      f'@40 and @42 constant ({int(b40[0])}, {int(b42[0])}); bytes 1 and 3 of f32@44: {int(b44[0])}->{int(b44[-1])}, '
                      f'{int(b46[0])}->{int(b46[-1])} (0x{h0} -> 0x{h1})', 'constant; 71->72 and 148->114 are bytes of the float',
                      item='bytes @40 / @42 and the float'))
    return out


@tclaim('apid.0018', S_CARD, '0x018: ~16379-Hz counter losing ~3.94 s every ~160 s (13 events) from before the dumps; u16 fields',
        quotes=[(DATA, "u32@10 free-runs at ~16379 Hz (nominal 2^14) and loses ~64500 ticks (~3.94 s) every ~160 s — 13 events, flag@116 drops 1->0 one packet after 12/13 of them; the cycle exists BEFORE the dump window"),
                (DATA, "hk_fields' 'f32@19' is a misparse: region is u16 channels"),
                (DATA, "(u16@18 in {202,203}; @26 = noisy ADC 3981-5046)"),
                (DATA, 'Dumps-per-8s-interval is 8-or-0 with the stream unchanged across the window boundary (u16@26 mean 4545 in-window vs 4582 out).'),
                (DATA, 'Fast diagnostics of one unit with an internal ~160 s duty cycle — NOT correlated with the dump activity')])
def _(ctx):
    S = sel(ctx, 0x18)
    t = times(S)
    c = U(S, 10, 4).astype(float)
    rate = float(np.median(np.diff(c) / np.diff(t)))
    dev = np.diff(c) - rate * np.diff(t)
    big = [i for i in range(len(dev)) if dev[i] < -30000]
    fl = [r['data'][10 + 116] for r in S]
    drops = [i for i in range(1, len(fl)) if fl[i - 1] == 1 and fl[i] == 0]
    with_loss = sum(1 for i in big if i + 1 in drops)
    td = np.array([d['t'] for d in dumps(ctx)])
    v18, v26 = U(S, 18, 2), U(S, 26, 2)
    inw = (t >= td[0]) & (t <= td[-1])
    cnt = collections.Counter(int(np.sum((td > t[i]) & (td <= t[i + 1]))) for i in range(len(t) - 1))
    sp = np.diff([t[i + 1] for i in big])
    out = [expect_rounds_to(rate, '16379', item='tick rate (Hz)'), expect_eq(len(big), 13, item='loss events'),
           expect(abs(np.median(-dev[big]) - 64500) < 1000, f'{-dev[big].max():.0f}..{-dev[big].min():.0f} ticks', '~64500', item='loss size'),
           expect_rounds_to(float(np.median(-dev[big]) / rate), '3.94', item='loss (s)'),
           expect(rnd(float(np.median(sp)), 0) == 160, f'{sp.min():.0f}..{sp.max():.0f} s, median {np.median(sp):.0f}', '~160 s', item='spacing'),
           expect_eq(with_loss, 12, note='the flag is 0 from the first packet that shows the loss (the packet after the last good one)', item='flag drops'),
           expect(t[big[0] + 1] < td[0], f'first loss at {t[big[0] + 1]:.1f}, first dump {td[0]:.1f}', 'before the dump window', item='before the dumps'),
           expect_eq(sorted(set(v18.tolist())), [202, 203], item='u16@18'),
           expect_eq((int(v26.min()), int(v26.max())), (3981, 5046), item='u16@26 range'),
           expect((rnd(v26[inw].mean(), 0), rnd(v26[~inw].mean(), 0)) == (4545, 4582), f'{v26[inw].mean():.1f} in / {v26[~inw].mean():.1f} out', '4545 / 4582', item='u16@26 means')]
    out.append(WARN(dict(sorted(cnt.items())), '8-or-0', 'true for all intervals except the two that straddle the window edges (3 and 5 dumps)',
                    item='dumps per 8-s interval') if set(cnt) - {0, 8} else PASS(dict(cnt), '8-or-0', item='dumps per 8-s interval'))
    f19 = F32(S, 19)
    b19 = sorted({pl(r, 19, 1)[0] for r in S})
    v20, v22 = U(S, 20, 2), U(S, 22, 2)
    out.append(INFO(f"supported: the sign/exponent byte of 'f32@19' is the low byte of u16@18 ({b19}), so the float ({f19.min():.3g}..{f19.max():.3g}) "
                    f'straddles small integer channels (u16@20 {v20.min()}..{v20.max()}, u16@22 {v22.min()}..{v22.max()})', item="'f32@19' is a misparse"))
    return out


@tclaim('apid.0023', S_CARD, '0x023/0x13 f32@287 = 132100 x {1,4,16}: x16 at the first sample of the dump train (<= 67 s), x4 dips, back <= 68 s after',
        quotes=[(DATA, 'f32@287 takes only 3 values = 132100 x {1,4,16}: 132100 before the dumps, x16 (2113600) at OBT 227050051 (first 120-s sample after dump start 227049983.7, <= 67 s), dips to x4 (528400) at 227050411/227050891/227051731, back to 132100 at 227051851 (first sample after dump end 227051782.7, <= 68 s).'),
                (DATA, '0023/0x13 f32@287 steps exactly x16 (132100 -> 2113600) at the first 120-s sample after the train starts (<= 67 s) and reverts at the first sample after it ends (<= 68 s)'),
                (DATA, 'Reads like a data-rate/load setting (132100 ~ 132.1 kbps?) — the best HK correlate of the dump session.')])
def _(ctx):
    S = sel(ctx, 0x23, 0x13)
    t = times(S)
    v = F32(S, 287)
    vals = sorted(set(v.tolist()))
    td = np.array([d['t'] for d in dumps(ctx)])
    first16 = int(np.argmax(v == vals[2]))
    back = len(v) - 1 - int(np.argmax(v[::-1] != vals[0])) + 1
    dips = [rnd(t[i], 0) for i in range(1, len(v)) if v[i] == vals[1] and v[i - 1] != vals[1]]
    return [expect(len(vals) == 3 and vals[1] / vals[0] == 4 and vals[2] / vals[0] == 16, f'{vals}', '132100 x {1, 4, 16} exactly', item='values'),
            expect(np.all(v[t < td[0]] == vals[0]), 'all samples before the first dump at 132100', '132100 before', item='before'),
            expect(t[first16 - 1] < td[0] < t[first16], f'x16 first at {t[first16]:.1f}', 'first sample after dump start', item='step'),
            expect_rounds_to(t[first16], '227050051', item='step OBT'), expect_rounds_to(t[first16] - td[0], '67', item='after dump start (s)'),
            expect_eq(dips, [227050411, 227050891, 227051731], item='x4 dips'),
            expect(t[back - 1] < td[-1] < t[back], f'back to 132100 at {t[back]:.1f}', 'first sample after dump end', item='revert'),
            expect_rounds_to(t[back], '227051851', item='revert OBT'), expect_rounds_to(t[back] - td[-1], '68', item='after dump end (s)'),
            INFO('"132100 ~ 132.1 kbps?" (a data-rate/load setting) is a reading, not recomputable', item='meaning')]


@tclaim('apid.dump-tracker', S_CARD, "'The ONLY parameter found that tracks the dump window' (0x023/0x13 f32@287)",
        quotes=[(DATA, 'Housekeeping carrying the ONLY parameter found that tracks the dump window — a x4/x16 rate/load register'),
                (DATA, 'The only HK parameter that tracks the message-dump window: 0023/0x13 f32@287')])
def _(ctx):
    S6 = sel(ctx, 0x13, 0x06)
    t6, c = times(S6), U(S6, 14, 2)
    td = np.array([d['t'] for d in dumps(ctx)])
    out_steps = [int(c[i + 1] - c[i]) for i in range(len(c) - 1) if t6[i + 1] < td[0] or t6[i] > td[-1]]
    in_steps = [int(c[i + 1] - c[i]) for i in range(len(c) - 1) if t6[i] >= td[0] and t6[i + 1] <= td[-1]]
    return WARN(f'0x013/0x06 u16@14 also follows the window: steps {sorted(set(out_steps))} outside, {sorted(set(in_steps))} inside (+2 per dump)',
                'the only one', 'as a level register f32@287 is the only one found; the 0x013 event counter (on the 0x13 card) follows the window too')


@tclaim('apid.0033', S_CARD, '0x033: 65536-Hz uptime 20772 -> 22812 s, rate 65535.87/s, boot at OBT ~227028990.8 (~5.7 h before the session)',
        quotes=[(DATA, 'Uptime 20772 -> 22812 s (18 samples, 120 s apart) at rate 65535.87/s => subsystem boot epoch OBT ~227028990.8 (~5.7 h before the session start). One delta short by 256 ticks (-3.9 ms) at interval 12. 16/17 deltas = exactly 120*65536.'),
                (DATA, 'One subsystem boot epoch recovered from an uptime clock (0033, OBT ~227,028,991).')])
def _(ctx):
    S = sel(ctx, 0x33)
    t = times(S)
    v = U(S, 10, 4).astype(float)
    dv = np.diff(v)
    other = [(i + 1, int(d - 120 * 65536)) for i, d in enumerate(dv) if d != 120 * 65536]
    boot = t - v / 65536
    return [expect_rounds_to(v[0] / 65536, '20772', item='uptime first (s)'), expect_rounds_to(v[-1] / 65536, '22812', item='uptime last (s)'),
            expect(len(S) == 18 and np.allclose(np.diff(t), 120), f'{len(S)} samples, {sorted(set(np.round(np.diff(t), 1)))} s', '18, 120 s apart', item='sampling'),
            expect_rounds_to((v[-1] - v[0]) / (t[-1] - t[0]), '65535.87', item='rate (endpoint)'),
            expect_rounds_to(float(boot.mean()), '227028990.8', item='boot epoch OBT'), expect_rounds_to(float(boot.mean()), '227028991', item='headline'),
            expect_rounds_to((t_first(ctx) - boot.mean()) / 3600, '5.7', item='before the session (h)'),
            expect_eq(other, [(12, -256)], item='deltas != 120 x 65536'), expect_rounds_to(256 / 65536 * 1000, '3.9', item='-256 ticks (ms)')]


@tclaim('apid.0043', S_CARD, '0x043: f32 ranges @31, @392, @204 and the huge @78, @194 (4 samples at 600 s)',
        quotes=[(DATA, 'Task/CPU tick and load counters; f32 ranges e.g. @31 -4413..-0.0014 (mono incr), @392 3.03..24.91 (incr), @204 2.19e8..7.78e8.'),
                (DATA, 'Caveat: several huge-magnitude \'f32\' fields (@78 5.65e9, @194 4.62e9) may be misclassified counter bytes (only 4 samples at 600 s).'),
                (DATA, 'Software/CPU statistics of a processing unit (coarse — only 4 samples)')])
def _(ctx):
    S = sel(ctx, 0x43)
    f = {o: F32(S, o) for o in (31, 392, 204, 78, 194)}
    return [expect_eq(len(S), 4, item='samples'), expect_rounds_to(round(float(np.median(np.diff(times(S))))), '600', item='period (s)'),
            expect(rnd(f[31][0], 0) == -4413 and rnd(f[31][-1], 4) == -0.0014 and np.all(np.diff(f[31]) > 0), np.round(f[31], 4).tolist(), '-4413..-0.0014 incr', item='@31'),
            expect(rnd(f[392][0], 2) == 3.03 and rnd(f[392][-1], 2) == 24.91 and np.all(np.diff(f[392]) > 0), np.round(f[392], 3).tolist(), '3.03..24.91', item='@392'),
            sig(float(f[204].min()), '2.19e8', item='@204 min'), sig(float(f[204].max()), '7.78e8', item='@204 max'),
            sig(float(f[78].max()), '5.65e9', item='@78 max'), sig(float(f[194].max()), '4.62e9', item='@194 max')]


@tclaim('apid.0053-ascii', S_CARD, "0x053: the only real ASCII of the session - the 466/467 equipment ID tables",
        quotes=[(DATA, "(1) ID tables: '466_CAL_06 / NJ7_BIT_00 / NE4_CTL_... / 3R4_DGN_00', serials '3000_SN460/552/553', '9666NJ_466 001_454768 002_454935 003_455241' (unit 466) and the 467 twin"),
                (DATA, "literal placeholder 'xxxxxxxxxx' for one unpopulated SN"),
                (DATA, 'Thermal + device HK hub: the only real ASCII in the session (equipment ID tables)')])
def _(ctx):
    txt = b''.join(bytes(r['data']) for r in sel(ctx, 0x53))
    need = [b'466_CAL_06', b'NJ7_BIT_00', b'NE4_CTL_', b'3R4_DGN_00', b'3000_SN460', b'3000_SN552', b'3000_SN553', b'9666NJ_466',
            b'001_454768', b'002_454935', b'003_455241', b'467_CAL_', b'9666NJ_467', b'xxxxxxxxxx']
    miss = [n.decode() for n in need if n not in txt]
    ident = re.compile(rb'[A-Z0-9]{3,}_[A-Z0-9]{2,}')
    where = sorted({f"0x{r['apid']:03x}" for r in P(ctx) if ident.search(bytes(r['data'][14:-2] if r['sec'] else r['data']))})
    return [expect(not miss, f'{len(need) - len(miss)}/{len(need)} strings found' + (f', missing {miss}' if miss else ''), 'ID tables', item='strings'),
            expect_eq(where, ['0x053'], note='identifier-like text (ABC_12) in payloads', item='only APID with text')]


@tclaim('apid.0053-fastest', S_CARD, "0x053 'the fastest HK (8 s)'",
        quotes=[(DATA, 'the fastest HK (8 s), a rotating mechanism, and bulk thermistor tables')])
def _(ctx):
    per = collections.defaultdict(list)
    for r in P(ctx):
        if r['svc'] == 3:
            per[(r['apid'], r['sid'], r['sub'])].append(r['t'])
    p = sorted((round(float(np.median(np.diff(v))), 1), f'0x{a:03x}/0x{s:02x} TM(3,{b})') for (a, s, b), v in per.items() if len(v) > 2)
    p53 = min(x for x in p if x[1].startswith('0x053'))
    faster = [x for x in p if x[0] < p53[0]]
    return WARN(f'0x053 fastest SID: {p53[1]} every {p53[0]:.0f} s; faster or equal: {[f"{b} {a:.0f} s" for a, b in p[:3]]}', 'the fastest HK (8 s)',
                'true of 0x053 itself, not of the session: 0x0b3 sid 0xaa (TM(3,25)) runs every 4 s') if faster else PASS(p53)


@tclaim('apid.0053-2a', S_CARD, "0x053/0x2a @29: CTOF x159 / CUOF x39 / CUPF x81 / EWRF x1 are u8 channels beside an f32 exponent byte 0x46",
        quotes=[(DATA, "(2) sid 0x2a offset 29 'mode string' CTOF(x159)/CUOF(x39)/CUPF(x81)/EWRF(x1) is NOT text: three u8 channels drifting +1-2 counts beside a f32 exponent byte 0x46; the lone EWRF = simultaneous +2/+3 spike for exactly one 8-s sample at OBT 227050671.9, ~51 s before the two 0x2fa TCs.")])
def _(ctx):
    S = sel(ctx, 0x53, 0x2A)
    codes = [bytes(pl(r, 29, 4)) for r in S]
    cnt = collections.Counter(c.decode('latin1') for c in codes)
    i = codes.index(b'EWRF')
    base = codes[i - 1]
    spike = [codes[i][k] - base[k] for k in range(3)]
    tc = min(v[1] for (a, s), v in tcs(ctx).items() if a == 0x2FA)
    v32 = F32(S, 32)
    return [expect_eq(dict(cnt), {'CTOF': 159, 'CUOF': 39, 'CUPF': 81, 'EWRF': 1}, item='codes'),
            expect(all(c[3] == 0x46 for c in codes) and 8192 <= v32.min() and v32.max() < 32768, f'byte@32 = 0x46 in all {len(S)}; f32@32 {v32.min():.0f}..{v32.max():.0f}',
                   'f32 exponent byte 0x46', item='0x46'),
            expect(all(max(c[k] for c in codes) - min(c[k] for c in codes) <= 3 for k in range(3)),
                   [sorted(set(c[k] for c in codes)) for k in range(3)], 'u8 channels within a few counts', item='three u8 channels'),
            expect(sorted(spike) == [2, 3, 3] and codes[i + 1] == base, f'EWRF vs previous {base.decode()}: {spike}, next {codes[i + 1].decode()}', '+2/+3 for one sample', item='spike'),
            expect_rounds_to(S[i]['t'], '227050671.9', item='EWRF OBT'), expect_rounds_to(tc - S[i]['t'], '51', item='before the 0x2fa TCs (s)')]


@tclaim('apid.0053-69', S_CARD, '0x053/0x69: four counters +40002-40003 per 120 s (196.6 / 74.5 / 308 s periods alias); 14 thermistors 4.5-15.1 C, all warming',
        quotes=[(DATA, '(3) 0x69 = continuously rotating mechanism: four counters advance 40002-40003 per 120-s sample (mod 65536) => 196.6 s period if under one turn per sample (74.5 s or 308 s also fit: the 120-s sampling aliases the rate), uninterrupted all session; 14 valid thermistors 4.5-15.1 C through the 00f3 curve, all warming.')])
def _(ctx):
    S = sel(ctx, 0x53, 0x69)
    t = times(S)
    incs = set()
    for o in (194, 196, 198, 200):
        v = U(S, o, 2)
        incs |= {int(x) % 65536 for x in np.diff(v)}
    d = max(incs)
    T = float(np.median(np.diff(t)))
    ohm = np.array([[f32(pl(r, o, 4)) for o in range(202, 258, 4)] for r in S])
    temp = ntc_temp(ctx, ohm)
    lo, hi = therm(ctx)['span']
    B, R25 = single_beta(ctx)
    temp_b = 1 / (1 / 298.15 + np.log(ohm / R25) / B) - 273.15
    out = [expect_eq(sorted(incs), [40002, 40003], item='counter steps (u16 @194/196/198/200, mod 65536)'),
           expect_rounds_to(65536 / d * T, '196.6', item='period if < 1 turn per sample (s)'),
           expect_rounds_to(65536 / (d + 65536) * T, '74.5', item='+1 turn alias (s)'),
           expect_rounds_to(65536 / (65536 - d) * T, '308', item='reverse alias (s)'),
           INFO('which of these is the real turn period cannot be decided from 120-s samples (the site says so); open point of the audit',
                item='aliasing (open point)'),
           expect(ohm.shape[1] == 14 and lo < ohm.min() and ohm.max() < hi, f'14 f32 @202..@254, {ohm.min():.0f}..{ohm.max():.0f} ohm (inside the 0x0f3 curve)',
                  '14 thermistors', item='channels'),
           expect(np.all(temp[-1] > temp[0]), f'all 14 end warmer (+{(temp[-1] - temp[0]).min():.2f}..+{(temp[-1] - temp[0]).max():.2f} C)', 'all warming', item='trend')]
    out.append(expect_rounds_to(float(temp.max()), '15.1', note=f'0x0f3 curve; single beta {temp_b.max():.2f} C', item='warmest (C)'))
    out.append(expect_rounds_to(float(temp.min()), '4.5', note=f'0x0f3 curve (Steinhart-Hart, residual {therm(ctx)["sh_res"]:.3f} K); single beta '
                                f'{temp_b.min():.2f} C; the coldest channel reads {ohm.max():.0f} ohm', item='coldest (C)'))
    return out


@tclaim('apid.0053-1d', S_CARD, '0x053/0x1d: eng 876.7 -> 991.1 (samples 26-28) -> 984.0, rawA MSB mirrors it inversely, rawB peaks 33610 -> 38714@21 -> 29603',
        quotes=[(DATA, '(4) 0x1d: eng 876.7 -> peak 991.1 (samples 26-28) -> 984.0 with rawA MSB inverse mirror; rawB ALSO peaks (33610->38714@21->29603), not a counter.')])
def _(ctx):
    S = sel(ctx, 0x53, 0x1D)
    eng = F32(S, 9)
    msb = U(S, 4, 1)
    rb = U(S, 6, 2)
    r = float(np.corrcoef(msb, eng)[0, 1])
    return [expect_rounds_to(eng[0], '876.7', item='first'), expect_rounds_to(eng.max(), '991.1', item='peak'),
            expect_eq(np.nonzero(eng == eng.max())[0].tolist(), [26, 27, 28], item='peak samples'), expect_rounds_to(eng[-1], '984.0', item='last'),
            expect(r < -0.9, f'r = {r:.3f}', 'inverse', item='rawA MSB (byte @4)'),
            expect((int(rb[0]), int(rb.max()), int(rb.argmax()), int(rb[-1])) == (33610, 38714, 21, 29603),
                   f'{rb[0]} -> {rb.max()}@{rb.argmax()} -> {rb[-1]}', '33610->38714@21->29603', item='rawB (u16@6)')]


@tclaim('apid.0053-25', S_CARD, '0x053/0x25: 7 channels decay in lockstep by ~35-40 % (1075 -> 688); u16@62 +300 per 30 s',
        quotes=[(DATA, '(5) 0x25: 7-channel lockstep decay ~35-40% (e.g. 1075->688) — charge/current tail-off-like; u16@62 = exact +300/30 s (10 Hz).')])
def _(ctx):
    S = sel(ctx, 0x53, 0x25)
    V = np.array([U(S, o, 2) for o in (28, 30, 32, 34, 36, 38, 42)]).T.astype(float)
    dec = 100 * (1 - V[-1] / V[0])
    C = np.corrcoef(V.T)
    v62 = U(S, 62, 2)
    return [expect(all(35 <= x <= 40 for x in dec), np.round(dec, 1).tolist(), '~35-40 %', item='decay first->last (u16 @28..@42)'),
            expect((int(V[0, 0]), int(V[-1, 0])) == (1075, 688), f'{V[0, 0]:.0f} -> {V[-1, 0]:.0f}', '1075->688', item='example'),
            expect(C.min() > 0.99, f'min pairwise r = {C.min():.4f}', 'lockstep', item='lockstep'),
            expect(set(np.diff(v62).tolist()) == {300} and np.allclose(np.diff(times(S)), 30, atol=0.11), f'steps {sorted(set(np.diff(v62).tolist()))}',
                   '+300 / 30 s', item='u16@62')]


@tclaim('apid.0053-ntc', S_CARD, '0x053 carries raw NTC resistances on the 0x0f3 grid, no degC; the 0x28 hot channels map to ~38-41 C',
        quotes=[(DATA, '(6) raw NTC resistances on the 00f3 grid (no degC values in 0x53); through the 00f3 curve (beta ~3547 K) the 0x28 hot channels read ~38-41 C, matching the 00f3 hot group.')])
def _(ctx):
    th = therm(ctx)
    grid = th['rawbytes']
    engb = {bytes(r['data'][521 + 4 * i:525 + 4 * i]) for r in th['rows'] for i in range(101)}
    hits = collections.Counter()
    degc = 0
    hot = []
    for r in sel(ctx, 0x53):
        d = bytes(r['data'][14:-2])
        for o in range(len(d) - 3):
            w = d[o:o + 4]
            if w in grid:
                hits[r['sid']] += 1
                if r['sid'] == 0x28 and grid[w] >= 36:
                    hot.append(grid[w])
            if w in engb:
                degc += 1
    return [expect(sum(hits.values()) > 1000, f'{sum(hits.values())} words equal to a 0x0f3 NTC raw, in SIDs {hexlist(sorted(hits))}', 'on the 00f3 grid', item='raw grid'),
            expect_eq(degc, 0, note='no 4-byte pattern of any 0x0f3 degC value', item='degC values in 0x053'),
            expect(rnd(min(hot), 0) == 38 and rnd(max(hot), 0) == 41, f'{min(hot):.2f}..{max(hot):.2f} C', '~38-41 C', item='0x28 hot channels')]


@tclaim('apid.0063', S_CARD, '0x063: a 200 x 37-B limit-check table over 7 SIDs (~185 checks, IDs rising from 0x18120004) and a 100 x 126-B group table',
        quotes=[(DATA, 'seven HK SIDs proven to be windows of ONE contiguous 200x37-B limit-check table (check-IDs strictly increasing from 0x18120004 across SID boundaries) plus a 100x126-B group-membership table (records align within each report; the logical table spans reports)'),
                (DATA, 'A PUS parameter-monitoring/limit-check table (~185 populated checks; multi-range checks: param 0x5a022fd appears 8x with different limits) plus a monitoring-group membership table (first group: 10 members [1,2,3,4,0x2a-0x2d,0x3d,0xa6]; member ID range matches 0013/0x81 param IDs).'),
                (DATA, 'Only live bit in the whole APID: sid 0xae payload byte 249 alternating 0x30/0x38 per report.'),
                (DATA, 'Check-ID continuity across SIDs proves they are memory windows, not independent reports.')])
def _(ctx):
    lim = [0x8B, 0x8C, 0x8D, 0x8E, 0x8F, 0xAE, 0xAF]
    rows = []
    for s in lim:
        d = bytes(sel(ctx, 0x63, s)[0]['data'][14:-2])
        if len(d) % 37:
            rows = None
            break
        rows += [d[37 * k:37 * k + 37] for k in range(len(d) // 37)]
    nib = lambda b, bo: (int.from_bytes(b, 'big') >> (len(b) * 8 - bo - 32)) & 0xFFFFFFFF
    ids = [nib(r, 124) for r in rows]
    nz = [x for x in ids if x]
    inc = {bo: all(b > a for a, b in zip([nib(r, bo) for r in rows if nib(r, bo)], [nib(r, bo) for r in rows if nib(r, bo)][1:])) for bo in (120, 124, 128)}
    multi = [r for r in rows if r[:4] == bytes.fromhex('05a022fd')]
    G = b''.join(bytes(sel(ctx, 0x63, s)[0]['data'][14:-2]) for s in range(0x90, 0x9D))
    first = [int.from_bytes(G[4 + 4 * j:8 + 4 * j], 'little') for j in range(G[0])]
    mem = []
    for k in range(len(G) // 126):
        rec = G[126 * k:126 * k + 126]
        mem += [int.from_bytes(rec[4 + 4 * j:8 + 4 * j], 'little') for j in range(rec[0])]
    r81 = bytes(sel(ctx, 0x13, 0x81)[0]['data'][14:-2])
    ids81 = {u(r81[i:i + 2]) for i in range(0, len(r81) - 2, 3)} - {0}
    sizes = {s: len(sel(ctx, 0x63, s)[0]['data']) - 16 for s in range(0x90, 0x9D)}
    live = []
    for s in sorted({r['sid'] for r in sel(ctx, 0x63)}):
        S = sel(ctx, 0x63, s)
        live += [(s, o - 10, sorted({r['data'][o] for r in S})) for o in range(14, len(S[0]['data']) - 2) if len({r['data'][o] for r in S}) > 1]
    ae = [r['data'][10 + 249] for r in sel(ctx, 0x63, 0xAE)]
    return [expect(rows is not None and len(rows) == 200, f'{len(rows)} rows of 37 B in {len(lim)} SIDs (6 x 29 + 26)', '200 x 37 B', item='limit-check table'),
            expect_eq(len(nz), 185, item='populated checks'),
            expect(nz[0] == 0x18120004 and inc[124], f'first 0x{nz[0]:08x}, strictly increasing over the 185', 'from 0x18120004', item='check IDs (bit offset 124)'),
            INFO(f'alignment: the IDs read 0x18120004.. only at a 4-bit offset (row bits 124-155); strictly increasing at offsets 124/128: {inc[124]}/{inc[128]}, '
                 f'not at 120: {inc[120]}; last populated 0x{nz[-1]:08x}', item='bit alignment (open point)'),
            expect(len(multi) == 8 and len(set(multi)) == 8, f'{len(multi)} rows start with 0x05a022fd, all different', '8x, different limits', item='multi-range'),
            expect(len(G) == 12600 and all(v == 1008 for k, v in sizes.items() if k != 0x9C) and sizes[0x9C] == 504,
                   f'{len(G)} B = 100 x 126; reports of {sorted(set(sizes.values()))} B = 8 or 4 records', '100 x 126 B, aligned', item='group table'),
            expect_eq(first, [1, 2, 3, 4, 0x2A, 0x2B, 0x2C, 0x2D, 0x3D, 0xA6], item='first group'),
            expect(set(mem) <= ids81, f'{len(mem)} member IDs, {min(mem)}..{max(mem)}, all among the 0x013/0x81 IDs ({min(ids81)}..{max(ids81)})', 'matches', item='member IDs'),
            expect(len(live) == 1 and live[0][:2] == (0xAE, 249) and ae == [0x30, 0x38, 0x30, 0x38], f'varying bytes: {[(hex(s), o, v) for s, o, v in live]}',
                   'only 0xae @249, 0x30/0x38', item='only live byte')]


@tclaim('apid.00c3', S_CARD, "0x0c3: counter-phased noisy ramps (+1.89 -> -0.91, -1.93 -> +1.16), paired sums to 0.905; 'Aev?rr??' = the 14.3413 float",
        quotes=[(DATA, "0x2f f32@9 falls +1.89 -> -0.91 while 0x9f f32@8 rises -1.93 -> +1.16 — near-opposite ramps, but both NOISY (step swings 0.5-1.0): paired sums reach |0.905|"),
                (DATA, "The recurring 'Aev?rr??' ASCII = the const 14.3413 f32 bytes.")])
def _(ctx):
    A_, B_ = sel(ctx, 0xC3, 0x2F), sel(ctx, 0xC3, 0x9F)
    a, b = F32(A_, 9), F32(B_, 8)
    ta, tb = times(A_), times(B_)
    s = np.array([x + b[np.argmin(np.abs(tb - tt))] for x, tt in zip(a, ta)])
    sa, sb = np.abs(np.diff(a)).max(), np.abs(np.diff(b)).max()
    aev = [(r['data'][23:27], f32(r['data'][23:27])) for r in A_ if bytes(r['data'][23:26]) == b'Aev']
    return [expect((rnd(a[0], 2), rnd(a[-1], 2), rnd(b[0], 2), rnd(b[-1], 2)) == (1.89, -0.91, -1.93, 1.16), f'{a[0]:+.3f} -> {a[-1]:+.3f}; {b[0]:+.3f} -> {b[-1]:+.3f}',
                   '+1.89 -> -0.91; -1.93 -> +1.16', item='ramps'),
            (PASS(f'largest steps {sa:.2f} and {sb:.2f}', '0.5-1.0', item='step swings') if 0.5 <= min(sa, sb) and max(sa, sb) <= 1.05 else
             WARN(f'largest steps {sa:.2f} (0x2f) and {sb:.2f} (0x9f)', '0.5-1.0', 'the 0x9f series has one step above 1.0', item='step swings')
             if 0.5 <= min(sa, sb) and max(sa, sb) < 1.2 else FAIL(f'largest steps {sa:.2f} and {sb:.2f}', '0.5-1.0', item='step swings')),
            expect_rounds_to(float(np.abs(s).max()), '0.905', note='each 0x2f sample with the nearest 0x9f sample', item='paired sums'),
            expect(len(aev) > 20 and all(14.3412 < v < 14.3416 for _, v in aev), f"{len(aev)} reports with 'Aev' at sid 0x2f @13: f32 {min(v for _, v in aev):.5f}..{max(v for _, v in aev):.5f}",
                   '14.3413', note='near-constant (rises slowly in the 5th digit)', item="'Aev?'")]


@tclaim('apid.00d3', S_CARD, '0x0d3: two redundant angle pairs: 45.0 -> 16.3 -> 65.5 deg and 9.7 -> min @29 -> -29.8 deg, -1.10 deg/min mean, not monotonic',
        quotes=[(DATA, 'theta1 = 0.785 rad (45.0 deg) -> min 0.284 (16.3 deg) mid-session -> 1.143 (65.5 deg), V-shaped; theta2 = +0.170 rad (9.7 deg) -> min -0.627 at sample 29 -> ends -0.521 (-29.8 deg) — mean rate -3.2e-4 rad/s (-1.10 deg/min) but NOT monotonic (rises over last 7 samples; correction).'),
                (DATA, 'HK of a 2-axis articulated mechanism (gimbal-like): two angles with redundant A/B channels'),
                (DATA, 'Rate does not match the 0053/0x69 rotation; gimbal vs sun-aspect identity open.')])
def _(ctx):
    S = sel(ctx, 0xD3, 0x2C)
    t = times(S)
    a, a2, b, b2 = F32(S, 15), F32(S, 27), F32(S, 19), F32(S, 31)
    rate = (b[-1] - b[0]) / (t[-1] - t[0])
    deg = math.degrees
    return [expect((rnd(a[0], 3), rnd(a.min(), 3), rnd(a[-1], 3)) == (0.785, 0.284, 1.143) and (rnd(deg(a[0]), 1), rnd(deg(a.min()), 1), rnd(deg(a[-1]), 1)) == (45.0, 16.3, 65.5),
                   f'{a[0]:.3f} -> {a.min():.3f} (sample {a.argmin()}) -> {a[-1]:.3f}', '0.785 -> 0.284 -> 1.143', item='theta1 (f32@15)'),
            expect((rnd(b[0], 3), rnd(b.min(), 3), int(b.argmin()), rnd(b[-1], 3), rnd(deg(b[0]), 1), rnd(deg(b[-1]), 1)) == (0.17, -0.627, 29, -0.521, 9.7, -29.8),
                   f'{b[0]:.3f} -> {b.min():.3f} @{b.argmin()} -> {b[-1]:.3f}', '+0.170 -> -0.627 @29 -> -0.521', item='theta2 (f32@19)'),
            sig(rate, '-3.2e-4', item='mean rate (rad/s)'), expect_rounds_to(deg(rate) * 60, '-1.10', item='deg/min'),
            expect(np.all(np.diff(b[29:]) > 0) and len(b) - 1 - 29 == 7, f'rises over samples 29..{len(b) - 1}', 'last 7 samples', item='not monotonic'),
            expect(np.abs(a - a2).max() < 0.01 and np.abs(b - b2).max() < 0.01, f'A/B differ by <= {max(np.abs(a - a2).max(), np.abs(b - b2).max()):.4f} rad',
                   'redundant channels', item='A/B (@27, @31)'),
            expect(abs(deg(rate) * 60) * 50 < 360 / 196.6 * 60, f'{abs(deg(rate)) * 60:.2f} deg/min vs {360 / 196.6 * 60:.0f} deg/min for a 196.6-s turn',
                   'does not match 0x69', item='vs the 0x053/0x69 rotation'),
            INFO('gimbal vs sun-aspect: identity not decidable from the data', item='identity')]


@tclaim('apid.00e3', S_CARD, '0x0e3: 8 varying bytes of 204; two thermistors 5.45-6.35 C (non-monotonic) and 2.72-3.08 C (warming)',
        quotes=[(DATA, 'Only 8 varying byte positions of 204. Temps: 5.45-6.35 C (non-monotonic) and 2.72-3.08 C (warming).'),
                (DATA, 'Both counters zero all session — the monitored events never occurred.')])
def _(ctx):
    S = sel(ctx, 0xE3)
    blk = [bytes(r['data'][14:-2]) for r in S]
    var = sum(1 for i in range(len(blk[0])) if len({x[i] for x in blk}) > 1)
    zero = sum(1 for i in range(len(blk[0])) if all(x[i] == 0 for x in blk))
    T1, T2 = ntc_temp(ctx, F32(S, 6)), ntc_temp(ctx, F32(S, 12))
    out = [expect_eq((var, len(blk[0])), (8, 204), item='varying bytes'),
           INFO(f'{zero} of {len(blk[0])} payload bytes are zero in all 19 reports; which of them are "the counters" is not stated', item='zeroed tables'),
           expect(0 < T1.argmin() < len(T1) - 1 or 0 < T1.argmax() < len(T1) - 1, f'min at sample {T1.argmin()}, max at {T1.argmax()}', 'non-monotonic', item='first trend'),
           expect(np.all(np.diff(np.round(T2, 3)) >= 0) and T2[-1] > T2[0], f'{T2[0]:.2f} -> {T2[-1]:.2f}, never falling', 'warming', item='second trend')]
    got = (rnd(T1.min(), 2), rnd(T1.max(), 2), rnd(T2.min(), 2), rnd(T2.max(), 2))
    want = (5.45, 6.35, 2.72, 3.08)
    off = np.array(got) - np.array(want)
    out.append(PASS(got, want, item='ranges') if np.abs(off).max() <= 0.011 else
               WARN(f'{got[0]:.2f}-{got[1]:.2f} and {got[2]:.2f}-{got[3]:.2f} C', '5.45-6.35 and 2.72-3.08 C',
                    f'raw ohm f32 @6/@12 through the 0x0f3 curve; every bound is {off.mean():+.2f} C off the page (single beta gives similar values)', item='ranges'))
    return out


@tclaim('apid.0153', S_CARD, "0x153: seven CUC time tags lagging the packet OBT by 1.6-2.7 s; the 'uptime' is OBT mod 65536 (0x0D880000 boundary)",
        quotes=[(DATA, "Seven CUC time tags tracking the packet OBT (lag 1.6-2.7 s); the 'uptime' ~32982.7 s is just their low 32 bits (OBT mod 65536 s), so there is no separate boot epoch here: 227016704 = 0x0D880000 is a 2^16-s boundary of the OBT counter."),
                (DATA, 'Software HK of a processing unit: seven OBT time tags + filter-like floats'),
                (DATA, 'proven structure/clocks; f32 identities open')])
def _(ctx):
    S = sel(ctx, 0x153)
    offs = (7, 135, 199, 263, 327, 391, 519)
    lag = np.array([[r['t'] - cuc(pl(r, o, 6)) for o in offs] for r in S])
    low = all(u(pl(r, o + 2, 4)) == ((u(pl(r, o, 4)) % 65536) << 16 | u(pl(r, o + 4, 2))) for r in S for o in offs)
    up = u(pl(S[0], 9, 4)) / 65536
    return [expect(rnd(lag.min(), 1) == 1.6 and rnd(lag.max(), 1) == 2.7, f'{lag.min():.2f}..{lag.max():.2f} s over {lag.size} tags', '1.6-2.7 s', item='lag'),
            expect(low, 'u32 at tag+2 = (coarse mod 65536) << 16 | fine, for all tags', 'low 32 bits', item='uptime = low bits'),
            expect(abs(up - S[0]['t'] % 65536) < 3, f'{up:.1f} s at the first report (OBT mod 65536 = {S[0]["t"] % 65536:.1f})', '~32982.7 s',
                   note='the 0.5-s gap to 32982.7 is the old V/fitted-rate figure', item='uptime value'),
            expect(0x0D880000 == 227016704 and 227016704 % 65536 == 0, '0x0D880000 = 227016704 = 3464 x 65536', '2^16-s boundary', item='boundary'),
            INFO('"filter-like floats": their identities are left open by the site and not decidable here', item='floats')]


@tclaim('apid.0163', S_CARD, '0x163: f32@20 falls monotonically -1.21e6 -> -2.06e11 (x1.7e5); f32@35 33049 -> 129.09; CUC clocks',
        quotes=[(DATA, 'f32@20 monotone DECREASING -1.21e6 -> -2.06e11 (magnitude x1.7e5 over the session — an accumulating/diverging quantity); f32@35 starts 33049, ends 129.09.'),
                (DATA, 'Software HK of another unit: clocks + one strongly diverging float')])
def _(ctx):
    S = sel(ctx, 0x163)
    a, b = F32(S, 20), F32(S, 35)
    lag = np.array([r['t'] - cuc(pl(r, 9, 6)) for r in S])
    return [expect(np.all(np.diff(a) < 0), 'strictly decreasing', 'monotone', item='f32@20'), sig(float(a[0]), '-1.21e6', item='first'),
            sig(float(a[-1]), '-2.06e11', item='last'), sig(float(a[-1] / a[0]), '1.7e5', item='ratio'),
            expect((rnd(b[0], 0), rnd(b[-1], 2)) == (33049, 129.09), f'{b[0]:.2f} -> {b[-1]:.3f}', '33049 -> 129.09', item='f32@35'),
            expect(np.abs(lag).max() < 120, f'CUC at @9 lags the packet OBT by {lag.min():.1f}..{lag.max():.1f} s', 'clocks', item='clocks')]


@tclaim('apid.0173', S_CARD, "0x173: the apparent 559240/s triple is one slow u16 report counter read one byte off; event snapshot bytes @196-@216",
        quotes=[(DATA, 'The apparent 559240/s triple is one slow counter: u32@273/@337/@401 start one byte into a u16 that adds 1 per 30-s report (read as the top byte of a 32-bit value, +1 per report looks like 2^24/30 = 559240/s); the u16 is the same in the three 64-byte blocks, each of which opens with a time tag.'),
                (DATA, '@196-@216 occasionally latch nonzero values (e.g. @202 in {00,82,84,87}) = sporadic event snapshot area.'),
                (DATA, 'Software HK pair: one near-dead stream + one counter-rich stream with sporadic event snapshots')])
def _(ctx):
    S = sel(ctx, 0x173, 0x7B)
    t = times(S)
    r32 = [(U(S, o, 4)[-1] - U(S, o, 4)[0]) / (t[-1] - t[0]) for o in (273, 337, 401)]
    cnt = [U(S, o, 2) for o in (272, 336, 400)]
    same = all(np.array_equal(cnt[0], c) for c in cnt)
    steps = sorted({int(x) for c in cnt for x in np.diff(c)})
    nxt = [bytes(pl(S[0], o + 2, 4)).hex() for o in (272, 336, 400)]
    tag = np.array([r['t'] - cuc(pl(r, 264, 6)) for r in S])
    v202 = sorted({pl(r, 202, 1)[0] for r in S})
    var = [o for o in range(0, len(S[0]['data']) - 12) if len({pl(r, o, 1)[0] for r in S}) > 1]
    s7a = sel(ctx, 0x173, 0x7A)
    var7a = sum(1 for o in range(0, len(s7a[0]['data']) - 12) if len({pl(r, o, 1)[0] for r in s7a}) > 1)
    out = [expect_eq(hexlist(v202), ['0x0', '0x82', '0x84', '0x87'], item='@202 values'),
           expect(all(196 <= o <= 216 for o in var if 190 <= o <= 220), f'varying bytes between @196 and @216: {[o for o in var if 196 <= o <= 216]}', '@196-@216', item='snapshot area'),
           expect(var7a < 0.1 * (len(s7a[0]['data']) - 12), f'0x7a: {var7a} of {len(s7a[0]["data"]) - 12} bytes vary', 'near-dead', item='0x7a')]
    out.append(expect(same and steps == [1] and all(abs(x - 2 ** 24 / 30) < 2 for x in r32[1:]) and np.abs(tag).max() < 60,
                      f'u32@273/337/401 read {r32[0]:.0f}/{r32[1]:.0f}/{r32[2]:.0f} per s; the u16 report counter @272/336/400 goes '
                      f'{cnt[0][0]} -> {cnt[0][-1]}, +1 per 30-s report, identical in the three blocks; each block opens with a CUC tag '
                      f'{tag.min():.1f}..{tag.max():.1f} s behind the packet OBT', 'one slow counter, read one byte off; 2^24/30 = 559240.5',
                      item='the apparent 559240/s triple'))
    return out


@tclaim('apid.0193', S_CARD, "0x193: two slow counters and a 1-kHz counter (u32@12, repeated at @60/@76); the 256000/s was u32@13 straddling a time tag; f32@45 -1.03e10..-6.41e8",
        quotes=[(DATA, 'Clean counter block: u32@12 counts 1000.00/s (+30000 per 30-s report, a 1-kHz tick, repeated at @60 and @76); the 256000/s once read here came from u32@13, whose low byte @16 is the first byte of a time tag. f32@45 -1.03e10..-6.41e8 (large negative accumulator).'),
                (DATA, 'Software HK: two slow counters + a 1-kHz counter')])
def _(ctx):
    S = sel(ctx, 0x193)
    t = times(S)
    f45 = F32(S, 45)
    c12 = U(S, 12, 4)
    c13 = U(S, 13, 4)
    lag = np.array([r['t'] - cuc(pl(r, 16, 6)) for r in S])
    r12 = (c12[-1] - c12[0]) / (t[-1] - t[0])
    r13 = (c13[-1] - c13[0]) / (t[-1] - t[0])
    lsb = sorted({pl(r, 16, 1)[0] for r in S})
    dmax = max(int(np.abs(c12.astype(np.int64) - U(S, o, 4).astype(np.int64)).max()) for o in (60, 76))
    c8, c72 = U(S, 8, 4), U(S, 72, 4)
    out = [sig(float(f45.min()), '-1.03e10', item='f32@45 min'), sig(float(f45.max()), '-6.41e8', item='f32@45 max'),
           expect(int(np.median(np.diff(c8))) == 1 and int(np.median(np.diff(c72))) == 1, f'u32@8 and u32@72: +{int(np.median(np.diff(c8)))} and '
                  f'+{int(np.median(np.diff(c72)))} per report (values {c8[0]}, {c72[0]})', 'two slow counters', item='two slow counters'),
           expect(dmax <= 1, f'u32@12 repeated at @60 and @76 within {dmax} tick', 'repeated at @60 and @76', item='repeats')]
    out.append(expect_rounds_to(float(r12), '1000.00', note='+30000 per 30-s report: a 1-kHz tick', item='u32@12 rate (/s)'))
    out.append(expect(lsb == [0x0D] and np.abs(lag).max() < 60 and abs(r13 - 256000) < 1000,
                      f'u32@13 gives {r13:.0f}/s with byte @16 always 0x0d, the first byte of a CUC tag {lag.min():.1f}..{lag.max():.1f} s behind the packet OBT',
                      'the 256000/s came from u32@13 and a time tag', item='where 256000/s came from'))
    return out


@tclaim('apid.02f3', S_CARD, '0x2f3: byte@591 = 3 (25) / 2 (12) in three windows; first 3->2 191-256 s after the 0x2fa TCs, within one sample of CTOF->CUOF',
        quotes=[(DATA, 'byte@591: value 3 (25 pkts) vs 2 (12 pkts); windows at 2: [227050979,227051039), [227051159,227051699), [227051759,227051879).'),
                (DATA, 'First 3->2 onset is 191-256 s AFTER the 0x2fa TCs (227050722.97/727.97) but within one 60-s sample of the 0053/0x2a mode change CTOF->CUOF at 227050943.9'),
                (DATA, 'Near-constant status page of the 0x2fa-side unit with ONE live mode byte')])
def _(ctx):
    S = sel(ctx, 0x2F3)
    t = times(S)
    b = [pl(r, 591, 1)[0] for r in S]
    runs, cur = [], None
    for tt, x in zip(t, b):
        if x == 2 and cur is None:
            cur = tt
        if x != 2 and cur is not None:
            runs.append((rnd(cur, 0), rnd(tt, 0)))
            cur = None
    tc = sorted(v[1] for (a, s), v in tcs(ctx).items() if a == 0x2FA)
    last3 = max(tt for tt, x in zip(t, b) if x == 3 and tt < runs[0][0])
    first2 = min(tt for tt, x in zip(t, b) if x == 2)
    cuof = min(r['t'] for r in sel(ctx, 0x53, 0x2A) if bytes(pl(r, 29, 4)) == b'CUOF')
    var = [o for o in range(0, len(S[0]['data']) - 12) if len({pl(r, o, 1)[0] for r in S}) > 1]
    out = [expect_eq(dict(collections.Counter(b)), {3: 25, 2: 12}, item='byte@591'),
           expect_eq(runs, [(227050979, 227051039), (227051159, 227051699), (227051759, 227051879)], item='windows at 2'),
           expect((rnd(last3 - tc[1], 0), rnd(first2 - tc[0], 0)) == (191, 256), f'{last3 - tc[1]:.1f}..{first2 - tc[0]:.1f} s', '191-256 s', item='onset after the TCs'),
           expect(last3 < cuof <= first2, f'CUOF first at {cuof:.1f}, inside ({last3:.1f}, {first2:.1f}]', 'within one sample', item='CTOF->CUOF')]
    out.append(PASS(var, '@591') if var == [591] else
               WARN(f'bytes {var} vary: @495 {sorted({pl(r, 495, 1)[0] for r in S})}, @563 {sorted({pl(r, 563, 1)[0] for r in S})}, @591 {{2, 3}}',
                    'ONE live mode byte', 'one mode byte, but two other bytes also change (slow 1-3-count readings)', item='live bytes'))
    return out


# ================================================================== IDLE STREAM
@tclaim('apid.07ff', S_IDLE, 'Idle stream 0x7FF: 1.83 MB, 224 049/229 230 (97.74 %) 8-byte words are PN9 windows on a +113-bit stride; the other 5 181 are PN9 with a skip (4 924 one splice)',
        quotes=[(DATA, "224,049/229,230 words (97.74%) are single PN9 windows on a +113-bit stride; the other 5,181 are PN9 broken by a forward phase skip inside the word (4,924 fit one splice exactly)"),
                (DATA, 'The idle stream (07ff, 1.83 MB) is PN9 filler (x^9+x^5+1): 97.74% (224,049/229,230) of 8-byte words are exact PN9 phase windows on a +113-bit stride, and the other 5,181 are PN9 runs broken by a forward phase skip inside the word (4,924 fit one splice exactly)'),
                (DATA, 'Idle/fill APID — PN9 (x^9+x^5+1) filler, NO hidden content'),
                (PAGE, '97.74% of the idle words are single PN9 windows and the rest are PN9 with phase skips'),
                (DATA, 'Open oddity: why the stride is exactly +113 (=64+49) bits.')])
def _(ctx):
    a = pn9_analysis(ctx)
    raw = b''.join(idle_words(ctx))
    f = _path(ctx, 'APID_Streams/artifacts/APID/apid_07ff.bin').read_bytes()
    st = a['stride'].most_common(1)[0]
    return [expect(raw == f, f'{len(raw)} B, identical to APID/apid_07ff.bin: {raw == f}', '1.83 MB', item='size'),
            expect_rounds_to(len(raw) / 1e6, '1.83', item='MB'),
            expect_eq((a['n'], a['match']), (229230, 224049), note='x^9+x^5+1: s[n] = s[n-5] xor s[n-9], MSB first', item='words that are one PN9 window'),
            expect_rounds_to(100 * a['match'] / a['n'], '97.74', item='%'), expect_eq(a['fails'], 5181, item='other words'),
            expect(st[0] == 113 and st[1] > 0.9 * a['match'], f'+{st[0]} bits for {st[1]} consecutive pairs (next: {a["stride"].most_common(3)[1:]})', '+113-bit stride', item='stride'),
            expect_eq(a['cls'].get('one splice', 0), 4924, note=str(dict(a['cls'])), item='one exact splice (prefix at the predicted phase, suffix after a 1-63-bit forward skip)'),
            expect(all(v == 0 for v in a['ctrl'].values()), a['ctrl'], 'no other convention matches', item='controls'),
            expect_eq(113, 64 + 49, item='113 = 64 + 49')]


@tclaim('apid.07ff-stats', S_IDLE, 'Idle stream: entropy 7.9991 b/B yet zlib 2.98 %, 0x00 suppressed (3527 vs 7163), no FFFF0690 / 0FFF markers',
        quotes=[(DATA, 'Entropy 7.9991 bits/byte yet zlib-compresses to 2.98% (structured); classic m-sequence 0x00 suppression (3527 vs mean 7163)'),
                (DATA, 'no FFFF0690 sync marker, no 0FFF pair, no headers, no payload'),
                (DATA, "no FFFF0690/0FFF markers, no headers - closing the 'is there more in the fill data' question")])
def _(ctx):
    raw = b''.join(idle_words(ctx))
    c = collections.Counter(raw)
    H = -sum(v / len(raw) * math.log2(v / len(raw)) for v in c.values())
    return [expect_rounds_to(H, '7.9991', item='entropy (bit/B)'),
            expect_rounds_to(100 * len(zlib.compress(raw, 9)) / len(raw), '2.98', item='zlib -9 (%)'),
            expect_eq(c[0], 3527, item='0x00 bytes'), expect_rounds_to(len(raw) / 256, '7163', item='mean count per byte value'),
            expect_eq((raw.count(bytes.fromhex('ffff0690')), raw.count(bytes.fromhex('0fff'))), (0, 0), item='markers')]


# ================================================================== TIME AND EPOCH
@tclaim('apid.epoch', S_EPO, 'The first dump left TGO at ~19:00 UTC (capture clock + 16.2-min light time), so OBT 0 ~ 2016-03-13 21:34 UTC, ~12 h before launch',
        quotes=[(DATA, 'Matched to the capture time and the light time, the first dump (OBT 227049983.7) left TGO at ~19:00 UTC on 2023-05-24, so OBT 0 = ~2016-03-13 21:34 UTC (~12 h before launch, not the launch instant).'),
                (DATA, 'matched to the capture clock and a 16.2-min light time, the first dump left TGO at ~19:00 UTC, the scheduled ASIS start on 2023-05-24, which puts OBT 0 near 2016-03-13 21:34 UTC, ~12 h before launch: the data fix the offset, not the epoch.'),
                (DATA, 'UTC offset from the capture clock and light time (+/-10 s, public date assumed); epoch not identified')])
def _(ctx):
    mjd, start, name = capture_start(ctx)
    fit = obt_frame_fit(ctx)
    d1 = sel(ctx, 0x17)[0]
    tod = start - dt.datetime(start.year, start.month, start.day)
    rx = dt.datetime(2023, 5, 24) + tod + dt.timedelta(seconds=d1['frame'] * fit['slope'])     # public date, capture time of day
    tau, dau = owlt(rx)
    tx = rx - dt.timedelta(seconds=tau)
    ep = tx - dt.timedelta(seconds=d1['t'] - 1)            # one leap second (2016-12-31) between the epoch and 2023
    before = (LAUNCH - ep).total_seconds() / 3600
    return [expect_rounds_to(d1['t'], '227049983.7', item='first dump OBT'),
            expect(abs((tx - dt.datetime(2023, 5, 24, 19)).total_seconds()) < 60, f'{tx:%Y-%m-%d %H:%M:%S} UTC (received {rx:%H:%M:%S}, frame {d1["frame"]})',
                   '~19:00 UTC', item='left TGO'),
            expect_rounds_to(tau / 60, '16.2', note=f'{dau:.3f} AU, JPL approximate elements', item='light time (min)'),
            expect(abs((ep - dt.datetime(2016, 3, 13, 21, 34)).total_seconds()) < 60, f'{ep:%Y-%m-%d %H:%M:%S} UTC', '~2016-03-13 21:34 UTC', item='OBT 0'),
            expect_rounds_to(before, '12', item='before launch (h)'),
            expect(fit['rmax'] - fit['rmin'] < 12, f'OBT = {fit["icpt"]:.1f} + {fit["slope"]:.6f} s x frame, residual {fit["rmin"]:+.1f}..{fit["rmax"]:+.1f} s',
                   '+/-10 s', item='anchor uncertainty'),
            INFO('which epoch the agency defined is not in the data (P-field 0x2E); only the offset is fixed', item='epoch')]


@tclaim('apid.capture-date', S_EPO, 'The date: the capture log says 2023-05-25, the site (and the public record) 2023-05-24',
        quotes=[(DATA, 'public date assumed'), (INDEX, 'On 24 May 2023 the ExoMars orbiter transmitted a simulated extraterrestrial message.'),
                (DATA, 'left TGO at ~19:00 UTC on 2023-05-24')])
def _(ctx):
    mjd, start, name = capture_start(ctx)
    fit = obt_frame_fit(ctx)
    d1 = sel(ctx, 0x17)[0]
    rx = start + dt.timedelta(seconds=d1['frame'] * fit['slope'])
    tau, _ = owlt(rx)
    ep = rx - dt.timedelta(seconds=tau) - dt.timedelta(seconds=d1['t'] - 1)
    return WARN(f'{name}: first MJD {mjd:.7f} = {start:%Y-%m-%d %H:%M:%S} UTC; with that date OBT 0 = {ep:%Y-%m-%d %H:%M} UTC '
                f'({(ep - LAUNCH).total_seconds() / 3600:+.1f} h from launch)', '2023-05-24',
                'the capture data cannot settle the day; the time of day (19:11 UTC) agrees; the page states its assumption')


@tclaim('apid.process', S_EPO, "Process figures: '42/53 confirmed, 11 refined' and the 30 November 2026 re-check",
        quotes=[(PAGE, '42/53 confirmed , 11 refined'), (PAGE, 'A further check against the raw packets (30 November 2026) corrected the uptime, acknowledgement, SID, β, PN9, epoch and clock statements below.')])
def _(ctx):
    return [expect_eq(42 + 11, 53, item='arithmetic'),
            INFO('a record of the author\'s own review process, not a property of the data', item='42/53'),
            INFO('history of the page (commit 0c10a40 of the site repository), not recomputable from the capture', item='30 November 2026')]

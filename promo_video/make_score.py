#!/usr/bin/env python3
"""Frontier Life Science 1.0 — original synthesized score (84.0 s, 100 BPM, D major).
Pure numpy/scipy; every cue is locked to the film timeline in scene.js.
"""
import os, time, sys
import numpy as np
from scipy.signal import butter, sosfilt, fftconvolve
from scipy.io import wavfile

SR = 48000
DUR = 84.0
N = int(round(SR * DUR))
BEAT = 0.6
BAR = 2.4
T = np.arange(N, dtype=np.float64) / SR
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
T0 = time.time()

def mtof(m): return 440.0 * 2.0 ** ((m - 69) / 12.0)
def saw(ph): return 2.0 * (np.mod(ph, 1.0)) - 1.0
def db(x): return 20 * np.log10(np.sqrt(np.mean(np.square(x))) + 1e-12)

def lowpass(x, fc, order=2):
    sos = butter(order, min(fc, SR * 0.45) / (SR / 2), btype='low', output='sos'); return sosfilt(sos, x)
def highpass(x, fc, order=2):
    sos = butter(order, max(fc, 10) / (SR / 2), btype='high', output='sos'); return sosfilt(sos, x)
def bandpass(x, f1, f2, order=2):
    sos = butter(order, [f1 / (SR / 2), min(f2, SR * 0.45) / (SR / 2)], btype='band', output='sos'); return sosfilt(sos, x)

def new(): return np.zeros((N, 2), dtype=np.float64)

PAD = new(); PIANO = new(); ARP = new(); BASS = new(); KICK = new(); CLAP = new(); HAT = new(); BELL = new(); SFX = new(); REV = new()

def add(buf, sig, at, gain=1.0, pan=0.0, rev=None, rev_gain=0.0):
    i = int(round(at * SR))
    if i >= N: return
    if i < 0: sig = sig[-i:]; i = 0
    n = min(len(sig), N - i)
    if n <= 0: return
    if sig.ndim == 1:
        th = (pan + 1.0) * np.pi / 4.0
        gl, gr = np.cos(th), np.sin(th)
        buf[i:i+n, 0] += sig[:n] * gain * gl
        buf[i:i+n, 1] += sig[:n] * gain * gr
        if rev is not None and rev_gain > 0:
            m = sig[:n] * gain * rev_gain
            rev[i:i+n, 0] += m * gl; rev[i:i+n, 1] += m * gr
    else:
        s = sig[:n] * gain
        buf[i:i+n] += s
        if rev is not None and rev_gain > 0:
            m = (s[:, 0] + s[:, 1]) * 0.5 * rev_gain
            rev[i:i+n, 0] += m; rev[i:i+n, 1] += m

def fade_edges(x, a=0.004, r=0.02):
    n = len(x); ia = min(int(a * SR), n // 2); ir = min(int(r * SR), n // 2)
    if ia > 0: x[:ia] *= np.linspace(0, 1, ia) ** 1.5
    if ir > 0: x[-ir:] *= np.linspace(1, 0, ir) ** 1.5
    return x

# ------------------------------------------------------------------ instruments
def pad_chord(notes, dur, bright=0.5, attack=0.28, release=1.15):
    n = int((dur + release) * SR)
    t = np.arange(n, dtype=np.float64) / SR
    L = np.zeros(n); R = np.zeros(n)
    for ni, m in enumerate(notes):
        f = mtof(m)
        for vi, (det, pan) in enumerate(((-6.0, -0.52), (6.0, 0.52))):
            ff = f * 2.0 ** (det / 1200.0)
            sig = np.zeros(n)
            for h in range(1, 6):
                fh = ff * h
                if fh > 5200: break
                ph = 2 * np.pi * fh * t + 0.37 * h * h + 0.13 * ni
                sig += np.sin(ph) / (h ** 1.15)
            sig *= (0.78 if vi == 0 else 1.0)
            th = (pan + 1.0) * np.pi / 4.0
            L += sig * np.cos(th); R += sig * np.sin(th)
    fc = 340 + 2500 * bright
    L = lowpass(L, fc, 2); R = lowpass(R, fc, 2)
    env = np.ones(n)
    ia = int(attack * SR); ir = int(release * SR)
    env[:ia] = (0.5 - 0.5 * np.cos(np.linspace(0, np.pi, ia)))
    env[-ir:] = (0.5 + 0.5 * np.cos(np.linspace(0, np.pi, ir)))
    lfo = 1.0 + 0.035 * np.sin(2 * np.pi * 0.11 * t + notes[0])
    L *= env * lfo; R *= env * lfo
    pk = max(np.max(np.abs(L)), np.max(np.abs(R))) + 1e-9
    return np.stack([L, R], axis=1) / pk

def piano(f, dur=2.9, bright=0.7, seed=0):
    n = int(dur * SR); t = np.arange(n, dtype=np.float64) / SR
    sig = np.zeros(n)
    for h in range(1, 9):
        fh = f * h * np.sqrt(1 + 0.00035 * h * h)
        if fh > 6800: break
        amp = (1.0 / (h ** 1.75)) * np.exp(-h * 0.16 * (1.2 - bright))
        dec = 0.95 + 0.32 * h
        sig += amp * np.exp(-t * dec) * np.sin(2 * np.pi * fh * t + 0.06 * h * h)
    rng = np.random.default_rng(seed)
    th = lowpass(rng.normal(0, 1, n), 1100, 2) * np.exp(-t * 48) * 0.045
    sig += th
    sig *= np.clip(t / 0.006, 0, 1)
    tail = min(int(0.25 * SR), n)
    sig[-tail:] *= np.linspace(1, 0, tail)
    return sig / (np.max(np.abs(sig)) + 1e-9)

def pluck(f, dur=0.85, bright=0.55):
    n = int(dur * SR); t = np.arange(n, dtype=np.float64) / SR
    sig = np.zeros(n)
    maxh = int(min(12, 6500.0 / f))
    for h in range(1, maxh + 1):
        amp = (1.0 / (h ** 1.18)) * (bright ** (0.22 * (h - 1)))
        dec = 2.5 + 1.15 * h * (0.65 + bright * 0.5)
        sig += amp * np.exp(-t * dec) * np.sin(2 * np.pi * f * h * t + 0.11 * h * h)
    sig += 0.22 * np.exp(-t * 5.5) * np.sin(2 * np.pi * f * 0.5 * t)
    sig *= np.clip(t / 0.0035, 0, 1)
    sig[-int(0.06 * SR):] *= np.linspace(1, 0, int(0.06 * SR))
    return sig / (np.max(np.abs(sig)) + 1e-9)

def bell(f, dur=2.2, bright=1.0):
    n = int(dur * SR); t = np.arange(n, dtype=np.float64) / SR
    ratios = [1.0, 2.005, 3.02, 4.1, 5.43]; amps = [1.0, .42 * bright, .25 * bright, .12 * bright, .06 * bright]; decs = [2.1, 3.0, 4.3, 5.9, 7.4]
    sig = np.zeros(n)
    for r, a, d in zip(ratios, amps, decs):
        if f * r > 12000: continue
        sig += a * np.exp(-t * d) * np.sin(2 * np.pi * f * r * t + 0.2 * r)
    sig *= np.clip(t / 0.003, 0, 1)
    tail = min(int(0.12 * SR), n); sig[-tail:] *= np.linspace(1, 0, tail)
    return sig / (np.max(np.abs(sig)) + 1e-9)

def bass_note(m, dur, held=False):
    n = int(dur * SR); t = np.arange(n, dtype=np.float64) / SR
    f = mtof(m)
    sig = np.sin(2 * np.pi * f * t) + 0.26 * np.sin(2 * np.pi * 2 * f * t + 0.4) * np.exp(-t * (3.0 if held else 6.5))
    sig += 0.16 * lowpass(saw(f * t), 320, 2)
    if held:
        env = np.clip(t / 0.09, 0, 1) * np.clip((dur - t) / 0.28, 0, 1)
    else:
        env = np.clip(t / 0.008, 0, 1) * np.exp(-t * 2.4) * np.clip((dur - t) / 0.04, 0, 1)
    return sig * env

def kick(vel=1.0, soft=False):
    dur = 0.55 if not soft else 0.7
    n = int(dur * SR); t = np.arange(n, dtype=np.float64) / SR
    f = 45.0 + (115.0 if not soft else 80.0) * np.exp(-t * (34.0 if not soft else 22.0))
    ph = 2 * np.pi * np.cumsum(f) / SR
    body = np.sin(ph) * np.exp(-t * (7.2 if not soft else 4.8))
    body = np.tanh(1.7 * body) / np.tanh(1.7)
    click = highpass(np.random.default_rng(11).normal(0, 1, n), 1600, 2) * np.exp(-t * 160) * (0.09 if not soft else 0.03)
    sig = (body + click) * np.clip(t / 0.004, 0, 1)
    sig[-int(0.03 * SR):] *= np.linspace(1, 0, int(0.03 * SR))
    return sig * vel

def clap(seed=21):
    rng = np.random.default_rng(seed); n = int(0.34 * SR); t = np.arange(n, dtype=np.float64) / SR
    nz = bandpass(rng.normal(0, 1, n), 850, 4600, 2)
    env = np.zeros(n)
    for dt, amp, dec in ((0.0, .55, 150), (0.012, .65, 120), (0.026, .75, 85), (0.046, .45, 20)):
        i = int(dt * SR); env[i:] += amp * np.exp(-t[:n - i] * dec)
    sig = nz * env
    sig = sig / (np.max(np.abs(sig)) + 1e-9)
    sig += 0.18 * np.sin(2 * np.pi * 185 * t) * np.exp(-t * 36)
    tail = int(0.05 * SR); sig[-tail:] *= np.linspace(1, 0, tail)
    return sig

def hat(open_=False, seed=31):
    dur = 0.24 if open_ else 0.07
    n = int(dur * SR); t = np.arange(n, dtype=np.float64) / SR
    rng = np.random.default_rng(seed)
    sig = highpass(rng.normal(0, 1, n), 7200, 2) * np.exp(-t * (15.0 if open_ else 62.0))
    sig *= np.clip(t / 0.002, 0, 1)
    tail = min(int(0.02 * SR), n); sig[-tail:] *= np.linspace(1, 0, tail)
    return sig / (np.max(np.abs(sig)) + 1e-9)

def shaker(seed=41):
    n = int(0.09 * SR); t = np.arange(n, dtype=np.float64) / SR
    rng = np.random.default_rng(seed)
    sig = bandpass(rng.normal(0, 1, n), 4800, 9800, 2)
    env = (1 - np.exp(-t * 190)) * np.exp(-t * 68)
    sig *= env * np.clip((0.09 - t) / 0.02, 0, 1)
    return sig / (np.max(np.abs(sig)) + 1e-9)

def whoosh(dur=0.8, seed=1, rise=True, f_lo=220, f_hi=5200):
    rng = np.random.default_rng(seed); n = int(dur * SR); t = np.arange(n, dtype=np.float64) / SR; p = t / dur
    def layer(lo, hi, envpow):
        a = bandpass(rng.normal(0, 1, n), lo, hi, 2); b = bandpass(rng.normal(0, 1, n), lo, hi, 2)
        return a, b
    a1, b1 = layer(f_lo, f_hi * .55, 1.5); a2, b2 = layer(f_hi * .35, f_hi, 2.0)
    e1 = np.sin(np.pi * p) ** 1.3; e2 = np.sin(np.pi * p) ** 2.0 * (p if rise else 1 - p)
    L = (a1 * .8 + b1 * .35) * e1 + (a2 * .7 + b2 * .3) * e2 * 1.1
    R = (b1 * .8 + a1 * .35) * e1 + (b2 * .7 + a2 * .3) * e2 * 1.1
    sig = np.stack([L, R], axis=1)
    return sig / (np.max(np.abs(sig)) + 1e-9)

def reverse_swell(dur=1.1, seed=5, f_lo=700, f_hi=6200):
    rng = np.random.default_rng(seed); n = int(dur * SR); t = np.arange(n, dtype=np.float64) / SR; p = t / dur
    a = bandpass(rng.normal(0, 1, n), f_lo, f_hi, 2); b = bandpass(rng.normal(0, 1, n), f_lo, f_hi, 2)
    env = p ** 3.2
    L = (a * .8 + b * .3) * env; R = (b * .8 + a * .3) * env
    sig = np.stack([L, R], axis=1)
    tail = int(0.02 * SR); sig[-tail:] *= np.linspace(1, 0, tail)[:, None]
    return sig / (np.max(np.abs(sig)) + 1e-9)

def riser(dur=1.2, base=220.0, seed=7):
    rng = np.random.default_rng(seed); n = int(dur * SR); t = np.arange(n, dtype=np.float64) / SR; p = t / dur
    # shepard-like rising stack
    outL = np.zeros(n); outR = np.zeros(n)
    for k in range(-1, 5):
        f0 = base * 2 ** k; f = f0 * (1.0 + 2.4 * p ** 2)
        ph = 2 * np.pi * np.cumsum(f) / SR
        w = np.exp(-((k - 1.5) ** 2) / 7.0)
        s = np.sin(ph + 0.13 * k) * w * 0.5
        outL += s * (0.55 + 0.12 * k); outR += s * (0.55 - 0.1 * k)
    nz = bandpass(rng.normal(0, 1, n), 500, 6500, 2) * p ** 2.4 * 0.9
    outL = (outL + nz) * p ** 1.7; outR = (outR + np.roll(nz, 37)) * p ** 1.7
    sig = np.stack([outL, outR], axis=1)
    tail = int(0.01 * SR); sig[-tail:] *= np.linspace(1, 0, tail)[:, None]
    return sig / (np.max(np.abs(sig)) + 1e-9)

def boom(f0=66.0, f1=34.0, dur=3.2, seed=3):
    rng = np.random.default_rng(seed); n = int(dur * SR); t = np.arange(n, dtype=np.float64) / SR
    f = f1 + (f0 - f1) * np.exp(-t * 6.5)
    ph = 2 * np.pi * np.cumsum(f) / SR
    body = np.sin(ph) * np.exp(-t * 1.75)
    sub = np.sin(2 * np.pi * (f1 * 0.5) * t) * np.exp(-t * 2.6) * 0.5
    nz = lowpass(rng.normal(0, 1, n), 170, 2) * np.exp(-t * 4.2) * 0.55
    sig = np.tanh(1.6 * (body + sub + nz)) / np.tanh(1.6)
    sig *= np.clip(t / 0.006, 0, 1)
    tail = int(0.3 * SR); sig[-tail:] *= np.linspace(1, 0, tail)
    return sig / (np.max(np.abs(sig)) + 1e-9)

def crash(dur=2.3, seed=13):
    rng = np.random.default_rng(seed); n = int(dur * SR); t = np.arange(n, dtype=np.float64) / SR
    a = highpass(rng.normal(0, 1, n), 3600, 2) * (0.65 * np.exp(-t * 2.6) + 0.35 * np.exp(-t * 7.5))
    b = highpass(rng.normal(0, 1, n), 5200, 2) * (0.65 * np.exp(-t * 2.9) + 0.35 * np.exp(-t * 8.5))
    sig = np.stack([a, b], axis=1) * np.clip(t / 0.004, 0, 1)[:, None]
    tail = int(0.3 * SR); sig[-tail:] *= np.linspace(1, 0, tail)[:, None]
    return sig / (np.max(np.abs(sig)) + 1e-9)

def tick(freq=2800.0, dur=0.055):
    n = int(dur * SR); t = np.arange(n, dtype=np.float64) / SR
    sig = np.sin(2 * np.pi * freq * t) * np.exp(-t * 95) + 0.45 * highpass(np.random.default_rng(int(freq)).normal(0, 1, n), 3500, 2) * np.exp(-t * 240)
    sig *= np.clip(t / 0.0015, 0, 1)
    return sig / (np.max(np.abs(sig)) + 1e-9)

# ------------------------------------------------------------------ harmony
CH = {
    'D':  [50, 57, 62, 66, 69, 76],
    'Bm': [47, 54, 59, 62, 66, 69],
    'G':  [43, 50, 55, 59, 62, 66],
    'A':  [45, 52, 57, 61, 64, 71],
    'Df': [42, 50, 57, 62, 66, 69],
}
ROOT = {'D': 38, 'Bm': 35, 'G': 31, 'A': 33, 'Df': 42}

BARS = [
    (0.0, 2.4, 'D', .16, .56), (2.4, 2.4, 'Bm', .17, .5), (4.8, 1.2, 'G', .2, .44),
    (6.0, 2.4, 'D', .3, .68), (8.4, 2.4, 'Bm', .33, .7), (10.8, 1.2, 'A', .38, .74),
    (12.0, 2.4, 'D', .43, .82), (14.4, 2.4, 'G', .45, .84),
    (16.8, 2.4, 'G', .56, .88), (19.2, 2.4, 'A', .64, .92),
    (21.6, 2.4, 'D', .7, 1.04), (24.0, 2.4, 'Bm', .55, .92), (26.4, 2.4, 'G', .58, .94),
    (28.8, 2.4, 'D', .63, .92), (31.2, 2.4, 'A', .6, .9), (33.6, 2.4, 'Bm', .56, .88),
    (36.0, 2.4, 'D', .6, .9), (38.4, 2.4, 'G', .58, .88), (40.8, 2.4, 'A', .64, .94),
    (43.2, 2.4, 'Bm', .34, .84), (45.6, 2.4, 'G', .35, .82), (48.0, 2.4, 'A', .48, .92),
    (50.4, 2.4, 'D', .7, 1.04), (52.8, 2.4, 'A', .64, .98), (55.2, 2.4, 'Bm', .6, .94), (57.6, 1.2, 'G', .55, .86),
    (58.8, 2.4, 'Bm', .3, .8), (61.2, 2.4, 'G', .34, .84), (63.6, 2.4, 'Df', .38, .86),
    (66.0, 2.4, 'G', .5, .94), (68.4, 2.4, 'A', .64, 1.02),
    (70.8, 2.4, 'D', .76, 1.1), (73.2, 2.4, 'Bm', .64, 1.0), (75.6, 2.4, 'G', .64, 1.0),
    (78.0, 2.4, 'Df', .52, .92), (80.4, 2.4, 'D', .5, .94), (82.8, 1.2, 'D', .38, .72),
]

print('synthesizing pads / piano / arp ...', flush=True)
# pads
for (s, d, c, br, g) in BARS:
    ch = pad_chord(CH[c], d, bright=br, attack=0.3 if s > 0.05 else 1.0, release=1.15)
    add(PAD, ch, s, gain=g * 0.165, rev=REV, rev_gain=0.34)

# piano
PIANO_NOTES = [
    (0.6, 62, .72), (1.8, 69, .6), (3.05, 78, .85), (4.25, 76, .66),
    (6.02, 78, .7), (7.22, 76, .58), (8.42, 74, .62), (9.62, 69, .54), (10.82, 71, .6), (11.42, 74, .56),
    (12.05, 81, .68), (13.25, 78, .58), (14.45, 74, .62), (15.65, 71, .55),
    (16.85, 74, .68), (17.45, 78, .54), (18.05, 81, .6), (19.25, 76, .58), (20.45, 83, .64),
    (21.62, 74, .95), (22.22, 81, .7), (22.82, 78, .62), (24.02, 74, .68), (24.62, 78, .56), (25.22, 83, .62), (26.42, 71, .64), (27.02, 74, .56), (27.62, 79, .62),
    (28.82, 74, .7), (30.02, 78, .6), (31.22, 76, .64), (32.42, 73, .56), (33.62, 74, .64), (34.82, 71, .56),
    (36.02, 74, .68), (37.22, 81, .6), (38.42, 79, .64), (39.62, 74, .56), (40.82, 76, .62), (42.02, 73, .56),
    (43.22, 71, .66), (44.42, 78, .54), (45.62, 79, .62), (46.82, 74, .54), (48.02, 76, .6), (49.22, 81, .6),
    (50.42, 74, .82), (51.62, 81, .6), (52.82, 76, .66), (54.02, 73, .56), (55.22, 74, .64), (56.42, 78, .58), (57.02, 71, .54),
    (58.82, 71, .7), (59.42, 78, .56), (60.02, 74, .6), (61.22, 79, .64), (62.42, 74, .56), (63.62, 78, .6), (64.85, 76, .54),
    (66.02, 79, .72), (66.62, 74, .56), (67.22, 81, .62), (67.82, 76, .56), (68.42, 69, .64), (69.02, 73, .58), (69.62, 76, .62),
    (70.82, 74, .95), (71.42, 81, .66), (72.02, 78, .6), (73.22, 74, .64), (73.82, 78, .56), (74.42, 83, .6), (75.62, 79, .66), (76.22, 83, .56), (76.82, 74, .58), (77.42, 69, .68),
    (77.7, 74, .7), (78.9, 78, .58), (80.1, 81, .6), (81.3, 78, .54), (82.3, 74, .58),
]
for i, (t0, m, g) in enumerate(PIANO_NOTES):
    add(PIANO, piano(mtof(m), dur=3.0 if t0 > 70 else 2.7, bright=.65 + .25 * min(1, t0 / 70), seed=i), t0, gain=g * 0.31, pan=(-0.12 if i % 2 else 0.12), rev=REV, rev_gain=0.5)

# arps
ARP_BARS = [(6.0, 12.0, .055, 8), (12.0, 16.8, .068, 8), (16.8, 21.6, .082, 8), (21.6, 28.8, .07, 8),
            (28.8, 36.0, .062, 8), (36.0, 43.2, .036, 16), (50.4, 58.8, .07, 8), (66.0, 70.8, .082, 8), (70.8, 77.4, .078, 8)]
PAT8 = [0, 2, 1, 3, 2, 4, 3, 2]
PAT16 = [0, 2, 1, 3, 2, 4, 3, 2, 4, 3, 2, 4, 3, 5, 4, 2]
arp_i = 0
for (s, d, c, br, g) in BARS:
    segs = [ab for ab in ARP_BARS if s >= ab[0] - 1e-6 and s + d <= ab[1] + 1e-6]
    if not segs: continue
    steps_per_bar = segs[0][3]; gain = segs[0][2]
    step = BEAT if steps_per_bar == 8 else BEAT / 2
    nsteps = int(round(d / step)); pat = PAT8 if steps_per_bar == 8 else PAT16
    notes = [m + 12 for m in CH[c]]
    for k in range(nsteps):
        idx = pat[k % len(pat)] % len(notes)
        f = mtof(notes[idx])
        accent = 1.0 if (k % (2 if steps_per_bar == 8 else 4)) == 0 else (0.74 if k % 2 == 0 else 0.58)
        pan = 0.28 * (1 if k % 2 else -1)
        sig = pluck(f, dur=.8, bright=.55 + .12 * (k % 2))
        t0 = s + k * step
        add(ARP, sig, t0, gain=gain * accent, pan=pan, rev=REV, rev_gain=0.3)
        add(ARP, sig, t0 + 0.45, gain=gain * accent * 0.26, pan=-pan, rev=REV, rev_gain=0.2)
        add(ARP, sig, t0 + 0.9, gain=gain * accent * 0.09, pan=pan, rev=REV, rev_gain=0.15)
        arp_i += 1

# bass
print('bass / drums ...', flush=True)
def add_bass_groove(a, b, g=1.0):
    b0 = int(round(a / BEAT)); b1 = int(round(b / BEAT))
    for bi in range(b0, b1):
        bt = bi * BEAT
        if bt < a - 1e-6 or bt >= b - 1e-6: continue
        # find active chord root
        c = None
        for (s, d, cc, br, gg) in BARS:
            if s - 1e-6 <= bt < s + d - 1e-6: c = cc; break
        if c is None: continue
        r = ROOT[c]
        add(BASS, bass_note(r, .36), bt, gain=0.38 * g, rev=None)
        add(BASS, bass_note(r, .24), bt + 0.3, gain=0.22 * g, rev=None)
        if bi % 2 == 1:
            add(BASS, bass_note(r + 12, .16), bt + 0.45, gain=0.15 * g, rev=None)

for (a, b, g) in [(16.8, 21.6, .88), (21.6, 28.8, 1.0), (28.8, 43.2, .94), (50.4, 58.8, 1.0), (66.0, 70.8, .9), (70.8, 77.4, 1.05)]:
    add_bass_groove(a, b, g)
# soft held subs in sparse sections
for (s, d, c, br, g) in BARS:
    if (6.0 <= s < 12.0) or (43.2 <= s < 50.4) or (58.8 <= s < 66.0) or (s >= 77.4):
        gain = 0.3 if s >= 77.4 else (0.36 if s >= 58.8 else (0.42 if s >= 43.2 else 0.24))
        add(BASS, bass_note(ROOT[c], d * 0.98, held=True), s, gain=gain * 0.36, rev=None)

# drums
print('drums ...', flush=True)
kcache = {}; ccache = {}; hcache = {}; scache = {}
def K(vel=1.0, soft=False):
    key = (round(vel, 3), soft)
    if key not in kcache: kcache[key] = kick(vel, soft)
    return kcache[key]
def C(vel=1.0, seed=21):
    key = (round(vel, 3), seed)
    if key not in ccache: ccache[key] = clap(seed)
    return ccache[key]
def H(open_=False, vel=1.0):
    key = (open_, round(vel, 3))
    if key not in hcache: hcache[key] = hat(open_, 31)
    return hcache[key]
def SH(vel=1.0):
    key = round(vel, 3)
    if key not in scache: scache[key] = shaker(41)
    return scache[key]

def groove(a, b, kg=.5, cg=.16, hg=.045, sg=.035, clap_on=True, hats_on=True, shaker_on=True, k_ramp=None, c_ramp=None):
    b0 = int(round(a / BEAT)); b1 = int(round(b / BEAT))
    span = max(1, b1 - b0 - 1)
    for bi in range(b0, b1):
        bt = bi * BEAT
        f = (bi - b0) / span
        kv = kg * (1.0 if k_ramp is None else (k_ramp[0] + (k_ramp[1] - k_ramp[0]) * f))
        add(KICK, K(1.0), bt, gain=kv)
        if clap_on and (bi % 4 in (1, 3)):
            cv = cg * (1.0 if c_ramp is None else (c_ramp[0] + (c_ramp[1] - c_ramp[0]) * f))
            add(CLAP, C(1.0), bt, gain=cv, pan=-0.04, rev=REV, rev_gain=0.2)
        if hats_on:
            add(HAT, H(False, .9), bt + BEAT / 2, gain=hg, pan=0.22)
            add(HAT, H(False, .5), bt + BEAT / 4, gain=hg * 0.42, pan=-0.28)
            add(HAT, H(False, .55), bt + BEAT * 3 / 4, gain=hg * 0.45, pan=-0.28)
        if shaker_on:
            for q in range(4):
                add(HAT, SH(1.0 if q == 0 else .68), bt + q * BEAT / 4, gain=sg, pan=(0.18 if q % 2 else -0.16))

# 6.0-12.0: soft pulse only
for bi in range(10, 20):
    bt = bi * BEAT
    f = (bi - 10) / 9.0
    add(KICK, K(1.0, soft=True), bt, gain=0.25 + 0.17 * f)
    if bi >= 17:
        add(HAT, H(False, .6), bt + BEAT / 2, gain=0.024, pan=0.2)
# 12.0-16.8
groove(12.0, 16.8, kg=.4, cg=.115, hg=.032, sg=.024)
# 16.8-21.6
groove(16.8, 21.6, kg=.46, cg=.14, hg=.04, sg=.03)
# 21.6-28.8
groove(21.6, 28.8, kg=.5, cg=.16, hg=.044, sg=.032)
# 28.8-43.2
groove(28.8, 43.2, kg=.46, cg=.15, hg=.042, sg=.034)
# 43.2-50.4: breakdown
for bt, g in [(43.2, .34), (45.6, .32), (48.0, .34), (49.2, .28)]:
    add(KICK, K(1.0, soft=True), bt, gain=g)
for bt in (44.4, 46.8, 48.6):
    add(CLAP, C(.7, 22), bt, gain=0.06, pan=0.08, rev=REV, rev_gain=0.3)
# soft pluck ticks in breakdown
for k in range(8):
    add(ARP, pluck(mtof([76, 79, 81, 76, 74, 79, 81, 83][k]), .5, .45), 45.6 + k * 0.3, gain=0.038, pan=(-.2 if k % 2 else .2), rev=REV, rev_gain=.3)
# build snare into 50.4
for k in range(12):
    tt = 50.4 - 0.3 * (12 - k) / 2.0  # 16th roll over last 1.8 s
    add(CLAP, C(.8, 23 + k % 3), tt, gain=0.03 + 0.11 * (k / 11.0) ** 1.5, pan=-0.05, rev=REV, rev_gain=.2)
# 50.4-58.8
groove(50.4, 58.8, kg=.48, cg=.155, hg=.046, sg=.036)
# 58.8-66.0: sparse pulses + soft rim
for bt, g in [(58.8, .32), (61.2, .34), (63.6, .32), (64.8, .2)]:
    add(KICK, K(1.0, soft=True), bt, gain=g)
for bt in (59.4, 60.0, 60.6, 61.8, 62.4, 63.0, 64.2):
    add(HAT, H(False, .45), bt, gain=0.018 + .01 * (1 if bt > 61.2 else 0), pan=0.15)
# 66.0-70.8 build
groove(66.0, 70.8, kg=.42, cg=.13, hg=.038, sg=.03, clap_on=True, hats_on=True, shaker_on=True, k_ramp=(0.78, 1.05), c_ramp=(0.7, 1.08))
# roll into 70.8
for k in range(16):
    tt = 70.8 - 0.15 * (16 - k) / 2.0
    add(CLAP, C(.8, 24 + k % 3), tt, gain=0.035 + 0.115 * (k / 15.0) ** 1.4, pan=0.04 * (-1) ** k, rev=REV, rev_gain=.2)
# 70.8-77.4 finale groove
groove(70.8, 77.4, kg=.54, cg=.17, hg=.048, sg=.038)
add(HAT, H(True, 1.0), 70.8, gain=0.07, pan=0.1)
# soft transition hit into end card
add(KICK, K(1.0, soft=True), 77.4, gain=0.28)
for k in range(4):
    add(HAT, H(False, .5), 77.4 + k * 0.6, gain=0.03 * (0.85 ** k), pan=0.12 * (-1) ** k)

# ------------------------------------------------------------------ bells & sfx
print('bells / sfx ...', flush=True)
def chime(t0, m, gain=0.1, bright=1.0, dur=2.2, rev_gain=.45):
    add(BELL, bell(mtof(m), dur=dur, bright=bright), t0, gain=gain, pan=0.18 * (1 if int(m) % 2 else -1), rev=REV, rev_gain=rev_gain)

# cold open / nodes
chime(3.02, 86, .075, .8)
for t0, m, g in [(6.54, 86, .095), (7.14, 90, .105), (7.74, 93, .115)]:
    chime(t0, m, g, 1.0)
chime(8.02, 93, .045, .7); chime(8.27, 98, .045, .7)
chime(12.3, 81, .06, .8); chime(12.57, 86, .06, .8)
# shimmer at light cuts
def shimmer(t0, notes, gain=0.035, step=0.07):
    for i, m in enumerate(notes): chime(t0 + i * step, m, gain, .85, dur=1.8)
shimmer(16.82, [86, 88, 90, 93, 98], .036)
shimmer(28.82, [81, 86, 88, 93], .03)
shimmer(36.02, [86, 90, 93], .026)
shimmer(50.42, [86, 93, 98, 102], .04)
shimmer(70.82, [86, 90, 93, 98, 102], .045)
chime(21.62, 86, .13, 1.0, dur=2.8); chime(22.25, 93, .06, .9)
chime(24.02, 83, .055, .9); chime(26.42, 86, .055, .9)
chime(27.64, 91, .05, .9)
# task rows
for i, (t0, m) in enumerate([(29.86, 74), (30.13, 78), (30.4, 81)]): chime(t0, m, .06, .85, dur=1.4)
chime(30.56, 86, .05, .8)
# code scene ticks
for i in range(9):
    add(SFX, tick(2600 + i * 90, .045), 36.72 + i * .285, gain=0.032, pan=-.1 + i * .02, rev=REV, rev_gain=.15)
chime(39.64, 86, .055, .9, dur=1.5)
chime(38.0, 74, .05, .8)
# 33 tiles
for i in range(0, 33, 3):
    add(SFX, tick(1700 + i * 80, .04), 16.96 + i * 0.026, gain=0.028, pan=(i - 16) / 24.0, rev=REV, rev_gain=.1)
# reward rings and gates
for i, (t0, m) in enumerate([(44.25, 78), (44.55, 81), (44.85, 85), (45.15, 88)]): chime(t0, m, .05, .85, dur=1.6)
for i, t0 in enumerate([46.32, 46.47, 46.62]):
    add(SFX, tick(1100 - i * 90, .07), t0, gain=0.05, pan=0.1, rev=REV, rev_gain=.2)
# leaderboard: bar swishes + ticks + insight
for i in range(10):
    rs = 50.82 + i * 0.235
    add(SFX, whoosh(.26, seed=30 + i, rise=True, f_lo=700, f_hi=6500), rs - .03, gain=0.03, pan=(i % 2 - .5) * .4)
    add(SFX, tick(2300 + i * 60, .05), rs + .05, gain=0.032, pan=(i % 2 - .5) * .3, rev=REV, rev_gain=.15)
    add(SFX, tick(3300, .04), rs + .98, gain=0.024, pan=0.2, rev=REV, rev_gain=.12)
chime(54.88, 86, .09, 1.0, dur=2.0); chime(55.12, 93, .07, 1.0, dur=2.0)
# gap metrics + big 36
for i, (t0, m) in enumerate([(59.18, 74), (59.32, 78), (59.48, 81), (59.62, 86)]): chime(t0, m, .045, .8, dur=1.4)
chime(61.2, 86, .11, 1.0, dur=2.6); chime(61.65, 93, .055, .9, dur=2.2)
chime(64.0, 69, .06, .75, dur=2.6)
# standard lines
for t0, m, g in [(66.18, 86, .09), (66.98, 88, .095), (67.78, 90, .105)]: chime(t0, m, g, 1.0, dur=2.2)
chime(68.78, 83, .055, .85, dur=2.0)
# finale & end card
chime(71.1, 86, .1, 1.0, dur=2.6); chime(71.72, 93, .055, .9, dur=2.4)
chime(75.64, 91, .05, .9, dur=2.2)
chime(77.58, 86, .06, .8, dur=2.8); chime(78.92, 81, .05, .8, dur=2.6); chime(80.12, 86, .05, .8, dur=2.8); chime(82.2, 90, .035, .7, dur=2.2)

# whooshes & risers & impacts
def sfx_whoosh(t0, dur, gain, seed, rise=True, pan=0.0, rev_gain=.2, lo=220, hi=5200):
    add(SFX, whoosh(dur, seed=seed, rise=rise, f_lo=lo, f_hi=hi), t0, gain=gain, pan=pan, rev=REV, rev_gain=rev_gain)
def sfx_riser(t0, dur, gain, seed=7, base=220.0):
    add(SFX, riser(dur, base=base, seed=seed), t0, gain=gain, rev=REV, rev_gain=.25)
def sfx_impact(t0, gain=0.45, f0=66, f1=34, dur=3.2, seed=3, rev_gain=.25):
    add(SFX, boom(f0, f1, dur, seed), t0, gain=gain, rev=REV, rev_gain=rev_gain)
def sfx_crash(t0, gain=.09, seed=13):
    add(SFX, crash(seed=seed), t0, gain=gain, rev=REV, rev_gain=.35)

sfx_whoosh(15.92, .88, .075, 101, rise=True, pan=-.1, lo=300, hi=6200)
sfx_whoosh(20.98, .62, .105, 102, rise=True, pan=.1, lo=200, hi=5600)
sfx_impact(21.6, .46, 64, 36, 3.4, 3); sfx_crash(21.6, .085, 13)
sfx_whoosh(27.92, .82, .07, 103, rise=False, pan=.05, lo=400, hi=6500)
sfx_impact(28.8, .14, 74, 46, 1.8, 4, .2)
sfx_whoosh(35.42, .56, .055, 104, rise=True, pan=.12, lo=300, hi=5200)
sfx_whoosh(36.2, .9, .085, 105, rise=False, pan=.18, lo=260, hi=5600)
sfx_whoosh(42.55, .6, .075, 106, rise=True, pan=-.1, lo=200, hi=5600)
sfx_impact(43.2, .3, 60, 32, 3.0, 5, .3)
sfx_riser(49.1, 1.3, .105, 7, 196.0)
sfx_whoosh(49.25, 1.15, .08, 107, rise=True, pan=-.1, lo=180, hi=6200)
sfx_impact(50.4, .42, 64, 36, 3.2, 6); sfx_crash(50.4, .08, 14)
sfx_whoosh(57.9, .62, .07, 108, rise=True, pan=.1, lo=200, hi=5600)
sfx_impact(58.8, .24, 60, 33, 2.8, 7, .3)
sfx_impact(61.2, .28, 58, 34, 3.0, 8, .25); sfx_crash(61.2, .035, 15)
sfx_whoosh(65.15, .82, .06, 109, rise=True, pan=-.08, lo=300, hi=6000)
sfx_impact(66.0, .2, 62, 36, 2.4, 9, .25)
sfx_riser(69.35, 1.45, .125, 8, 196.0)
sfx_whoosh(69.55, 1.23, .095, 110, rise=True, pan=.12, lo=180, hi=6800)
sfx_impact(70.8, .5, 66, 36, 3.6, 10); sfx_crash(70.8, .095, 16)
sfx_whoosh(76.62, .75, .055, 111, rise=True, pan=.05, lo=300, hi=5200)
sfx_impact(77.4, .22, 58, 34, 3.0, 11, .35)

# ------------------------------------------------------------------ ducking, reverb, mix
print('ducking / reverb / mastering ...', flush=True)
def apply_duck(buf, intervals, amount):
    for (a, b) in intervals:
        i0 = int(a * SR); i1 = int(b * SR); tt = T[i0:i1]
        ph = (tt % BEAT) / BEAT
        env = 1.0 - amount * np.exp(-ph * 6.5) * (0.62 + 0.38 * np.cos(2 * np.pi * ph))
        edge = min(int(.14 * SR), (i1 - i0) // 2)
        w = np.ones(i1 - i0); w[:edge] = np.linspace(0, 1, edge) ** 2; w[-edge:] = np.linspace(1, 0, edge) ** 2
        buf[i0:i1] *= (1.0 - (1.0 - env) * w)[:, None]
DANCE = [(16.8, 43.2), (50.4, 58.8), (66.0, 77.4)]
apply_duck(PAD, DANCE, .2); apply_duck(ARP, DANCE, .16); apply_duck(BASS, DANCE, .15)

def make_ir(dur=2.9, decay=3.1, seed=11, lp=5600):
    rng = np.random.default_rng(seed); n = int(dur * SR); t = np.arange(n, dtype=np.float64) / SR
    noise = lowpass(rng.normal(0, 1, n), lp, 2)
    env = np.exp(-t * decay)
    ir = noise * env
    for dt, g in ((0.011, .32), (0.023, .24), (0.037, .18), (0.053, .13), (0.071, .1)):
        i = int(dt * SR); ir[i] += g * np.exp(-dt * decay)
    a = int(0.006 * SR); ir[:a] *= np.linspace(0, 1, a)
    return ir / np.sqrt(np.sum(ir ** 2) + 1e-12)
irL = make_ir(seed=11, lp=5600); irR = make_ir(seed=29, lp=5000)
wetL = fftconvolve(REV[:, 0], irL)[:N]; wetR = fftconvolve(REV[:, 1], irR)[:N]
WET = np.stack([wetL, wetR], axis=1)

# gentle high-pass at 28 Hz on mix
def hp_mix(x):
    sos = butter(2, 28.0 / (SR / 2), btype='high', output='sos'); return sosfilt(sos, x, axis=0)

GAINS = dict(pad=1.5, piano=1.34, arp=6.0, bass=0.68, kick=0.82, clap=2.8, hat=4.7, bell=3.1, sfx=0.94, wet=0.95)
for nm, bu, g in [('pad', PAD, GAINS['pad']), ('piano', PIANO, GAINS['piano']), ('arp', ARP, GAINS['arp']), ('bass', BASS, GAINS['bass']), ('kick', KICK, GAINS['kick']), ('clap', CLAP, GAINS['clap']), ('hat', HAT, GAINS['hat']), ('bell', BELL, GAINS['bell']), ('sfx', SFX, GAINS['sfx']), ('wet', WET, GAINS['wet'])]:
    print(f'  bus {nm:5s} peak={np.max(np.abs(bu*g)):.3f} rms={db(bu*g):6.1f} dB')

MIX = (PAD * GAINS['pad'] + PIANO * GAINS['piano'] + ARP * GAINS['arp'] + BASS * GAINS['bass'] + KICK * GAINS['kick'] +
       CLAP * GAINS['clap'] + HAT * GAINS['hat'] + BELL * GAINS['bell'] + SFX * GAINS['sfx'] + WET * GAINS['wet'])
MIX = hp_mix(MIX)
# smooth section balance print
for a, b, name in [(0, 6, 'cold open'), (6, 12, 'triplet'), (12, 16.8, 'links'), (16.8, 21.6, '33'), (21.6, 28.8, 'title'), (28.8, 36, 'task'), (36, 43.2, 'code'), (43.2, 50.4, 'verifier'), (50.4, 58.8, 'leaderboard'), (58.8, 66, 'gap'), (66, 70.8, 'standard'), (70.8, 77.4, 'finale'), (77.4, 83.0, 'end card')]:
    seg = MIX[int(a * SR):int(b * SR)]
    print(f'  section {name:12s} {a:5.1f}-{b:5.1f}  rms={db(seg):6.1f} dB  peak={np.max(np.abs(seg)):.3f}')

# master fade in/out + normalization + soft limiter
env = np.ones(N)
ia = int(0.7 * SR); env[:ia] = np.linspace(0, 1, ia) ** 1.4
io = int(2.3 * SR); env[-io:] = np.linspace(1, 0, io) ** 1.3
MIX *= env[:, None]
pk = np.max(np.abs(MIX))
MIX = MIX / pk * 0.92
# very gentle soft-knee saturation to tame any residual peaks, keeps headroom musical
MIX = np.tanh(MIX * 1.08) / np.tanh(1.08)
MIX = MIX / np.max(np.abs(MIX)) * 0.95
raw = os.path.join(OUT_DIR, 'score_raw.wav')
wavfile.write(raw, SR, MIX.astype(np.float32))
print(f'wrote {raw}  dur={len(MIX)/SR:.3f}s  peak={np.max(np.abs(MIX)):.3f}  rms={db(MIX):.1f} dB  elapsed={time.time()-T0:.1f}s')

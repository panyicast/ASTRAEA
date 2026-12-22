"""Synthesize a 60-second cinematic deep-space soundtrack + subtle telemetry/burn SFX
for the Chang'e-5 HPOP Trajectory Reconstruction Promo Video.

Uses only numpy + scipy (no external audio assets required).
Output: hpop/outputs/videos/ce5_promo_audio.wav (48 kHz, 16-bit stereo).
"""

from pathlib import Path
import numpy as np
from scipy.io import wavfile
from scipy.signal import butter, sosfiltfilt

SR = 48000
DUR = 60.0
N = int(SR * DUR)
t = np.arange(N, dtype=np.float64) / SR


def soft_pad_chord(freqs, t_start, t_end, amp=0.14, attack=1.8, release=2.4):
    """Warm detuned analog synth pad + cathedral-like harmonic shimmer."""
    i0 = max(0, int(t_start * SR))
    i1 = min(N, int(t_end * SR))
    if i1 <= i0:
        return np.zeros((N, 2), dtype=np.float64)
    lt = t[i0:i1] - t_start
    dur = t_end - t_start
    env = np.ones_like(lt)
    a_mask = lt < attack
    env[a_mask] = 0.5 * (1.0 - np.cos(np.pi * lt[a_mask] / attack))
    r_mask = lt > (dur - release)
    env[r_mask] *= 0.5 * (1.0 + np.cos(np.pi * (lt[r_mask] - (dur - release)) / release))

    left = np.zeros_like(lt)
    right = np.zeros_like(lt)
    for k, f in enumerate(freqs):
        # Slight stereo detune for lush cinematic width
        lfo = 1.0 + 0.0022 * np.sin(2 * np.pi * (0.18 + 0.05 * k) * lt + k)
        ph_l = 2 * np.pi * f * 0.9985 * lt + 0.4 * k
        ph_r = 2 * np.pi * f * 1.0015 * lt + 1.1 * k
        # Fundamental + warm 2nd + airy 3rd harmonic
        sig_l = (0.68 * np.sin(ph_l * lfo) + 0.22 * np.sin(2 * ph_l) + 0.08 * np.sin(3 * ph_l))
        sig_r = (0.68 * np.sin(ph_r * lfo) + 0.22 * np.sin(2 * ph_r) + 0.08 * np.sin(3 * ph_r))
        w = 1.0 / (1.0 + 0.22 * k)
        left += w * sig_l
        right += w * sig_r

    out = np.zeros((N, 2), dtype=np.float64)
    out[i0:i1, 0] = left * env * amp / max(1.0, len(freqs) * 0.55)
    out[i0:i1, 1] = right * env * amp / max(1.0, len(freqs) * 0.55)
    return out


def add_arpeggio_pulse(buf, t_start, t_end, notes, bpm=96, amp=0.065):
    """Interstellar-inspired delicate pulsing crystalline arpeggio."""
    step = 60.0 / bpm / 2.0  # eighth notes
    cur = t_start
    idx = 0
    while cur < t_end - 0.15:
        f = notes[idx % len(notes)]
        note_dur = min(step * 1.6, t_end - cur)
        i0 = int(cur * SR)
        i1 = min(N, int((cur + note_dur) * SR))
        lt = np.arange(i1 - i0) / SR
        env = np.exp(-lt * 6.2) * (1.0 - np.exp(-lt * 140.0))
        # Fade in/out of section
        sec_fade = min(1.0, (cur - t_start) / 2.5, (t_end - cur) / 2.5)
        sig = (0.75 * np.sin(2 * np.pi * f * lt) + 0.25 * np.sin(4 * np.pi * f * lt)) * env * amp * max(0.0, sec_fade)
        pan = 0.5 + 0.28 * np.sin(idx * 0.9)
        buf[i0:i1, 0] += sig * np.sqrt(1.0 - pan)
        buf[i0:i1, 1] += sig * np.sqrt(pan)
        cur += step
        idx += 1


def add_burn_rumble(buf, t_start, dur, amp=0.11):
    """Subtle low-pass filtered deep-space thruster rumble for major finite burns."""
    i0 = max(0, int(t_start * SR))
    i1 = min(N, int((t_start + dur) * SR))
    if i1 <= i0:
        return
    rng = np.random.default_rng(int(t_start * 1000) + 42)
    noise = rng.standard_normal(i1 - i0)
    sos = butter(4, [38, 165], btype="bandpass", fs=SR, output="sos")
    rumble = sosfiltfilt(sos, noise)
    rumble /= (np.max(np.abs(rumble)) + 1e-9)
    lt = np.arange(i1 - i0) / SR
    fade = np.minimum(1.0, lt / 0.5) * np.minimum(1.0, (dur - lt) / 0.6)
    fade = np.clip(fade, 0.0, 1.0)
    # Add deep 55 Hz sub harmonic
    sub = 0.45 * np.sin(2 * np.pi * 55.0 * lt)
    sig = (rumble * 0.7 + sub * 0.3) * fade * amp
    buf[i0:i1, 0] += sig
    buf[i0:i1, 1] += sig


def add_telemetry_ping(buf, t_sec, freq=1174.66, amp=0.055):
    """Crisp mission-control crystalline chime at act transitions / key events."""
    i0 = int(t_sec * SR)
    i1 = min(N, int((t_sec + 0.7) * SR))
    if i1 <= i0:
        return
    lt = np.arange(i1 - i0) / SR
    env = np.exp(-lt * 7.5) * (1.0 - np.exp(-lt * 220.0))
    sig = (np.sin(2 * np.pi * freq * lt) + 0.3 * np.sin(2 * np.pi * freq * 1.5 * lt)) * env * amp
    buf[i0:i1, 0] += sig * 0.85
    buf[i0:i1, 1] += sig * 1.0


def main():
    mix = np.zeros((N, 2), dtype=np.float64)

    # 1. Deep cosmic sub-drone (D1 = 36.71 Hz + D2 = 73.42 Hz)
    drone_env = np.minimum(1.0, t / 3.0) * np.minimum(1.0, (DUR - t) / 3.5)
    drone = (0.55 * np.sin(2 * np.pi * 36.71 * t) + 0.45 * np.sin(2 * np.pi * 73.42 * t)) * (0.09 + 0.03 * np.sin(2 * np.pi * 0.08 * t)) * drone_env
    mix[:, 0] += drone
    mix[:, 1] += drone

    # 2. Emotional chord progression across the 6 acts (D minor epic space palette)
    chords = [
        # Act 0 Opening: Dm9 mysterious
        ([73.42, 146.83, 220.00, 261.63, 329.63], 0.0, 7.5, 0.16),
        # Act 1 Translunar: Bbmaj7 hopeful ascent
        ([116.54, 174.61, 220.00, 293.66, 349.23], 6.5, 16.0, 0.18),
        # Act 2 Lunar Capture: Fmaj7 -> C/E dramatic majesty
        ([87.31, 174.61, 220.00, 261.63, 329.63], 15.2, 22.0, 0.20),
        ([98.00, 196.00, 261.63, 329.63, 392.00], 21.2, 28.0, 0.20),
        # Act 3 Transearth Return: Gm9 -> A7sus4 tension & homecoming
        ([98.00, 146.83, 233.08, 293.66, 349.23], 27.2, 33.2, 0.21),
        ([110.00, 164.81, 220.00, 293.66, 329.63], 32.4, 37.6, 0.22),
        # Act 4 Sun-Earth L1: Bbmaj9 -> C6 expansive deep space climax
        ([116.54, 174.61, 220.00, 261.63, 349.23, 523.25], 36.8, 43.0, 0.24),
        ([130.81, 196.00, 261.63, 329.63, 440.00, 587.33], 42.0, 47.2, 0.24),
        # Act 5 DRO & Finale: Dm11 resolution & awe
        ([73.42, 146.83, 220.00, 261.63, 329.63, 440.00], 46.2, 55.2, 0.23),
        ([73.42, 146.83, 220.00, 293.66], 53.8, 60.0, 0.18),
    ]
    for freqs, s, e, amp in chords:
        mix += soft_pad_chord(freqs, s, e, amp=amp)

    # 3. Crystalline pulsing arpeggios during active orbital phases
    add_arpeggio_pulse(mix, 5.5, 15.5, [293.66, 349.23, 440.00, 523.25, 440.00, 349.23], bpm=104, amp=0.055)
    add_arpeggio_pulse(mix, 16.0, 27.2, [349.23, 440.00, 523.25, 659.25, 523.25, 440.00], bpm=112, amp=0.062)
    add_arpeggio_pulse(mix, 28.0, 36.8, [293.66, 392.00, 466.16, 587.33, 466.16, 392.00], bpm=116, amp=0.065)
    add_arpeggio_pulse(mix, 37.5, 54.0, [293.66, 440.00, 523.25, 587.33, 659.25, 587.33, 523.25, 440.00], bpm=108, amp=0.072)

    # 4. Subtle thruster rumble synced with major finite-thrust maneuvers
    add_burn_rumble(mix, 4.3, 2.2, amp=0.12)   # TLI
    add_burn_rumble(mix, 15.8, 3.0, amp=0.13)  # LOI-1
    add_burn_rumble(mix, 21.3, 2.4, amp=0.11)  # LOI-2
    add_burn_rumble(mix, 27.8, 3.2, amp=0.12)  # TEI
    add_burn_rumble(mix, 34.5, 2.0, amp=0.11)  # Avoidance burn
    add_burn_rumble(mix, 41.0, 2.4, amp=0.10)  # SEL1 HOI
    add_burn_rumble(mix, 52.0, 2.4, amp=0.12)  # DROI

    # 5. Subtle mission-control telemetry chimes at chapter transitions
    for ts, fq in [(4.4, 880.0), (15.5, 1046.5), (27.5, 1174.66), (37.0, 1318.5), (46.5, 1174.66), (54.6, 880.0)]:
        add_telemetry_ping(mix, ts, freq=fq, amp=0.048)

    # Gentle low-pass + soft-clip mastering
    sos_lp = butter(2, 9500, btype="lowpass", fs=SR, output="sos")
    mix[:, 0] = sosfiltfilt(sos_lp, mix[:, 0])
    mix[:, 1] = sosfiltfilt(sos_lp, mix[:, 1])

    peak = np.max(np.abs(mix))
    if peak > 0:
        mix = np.tanh(mix / peak * 1.15) * 0.88

    # Clean fade-in / fade-out
    fi = int(0.8 * SR)
    fo = int(2.2 * SR)
    mix[:fi] *= np.linspace(0, 1, fi)[:, None]
    mix[-fo:] *= np.linspace(1, 0, fo)[:, None]

    out_path = Path(__file__).resolve().parent.parent / "outputs" / "videos" / "ce5_promo_audio.wav"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    wavfile.write(out_path, SR, (mix * 32767.0).astype(np.int16))
    print(f"Audio synthesized: {out_path} ({DUR:.1f}s, {SR}Hz stereo)")


if __name__ == "__main__":
    main()

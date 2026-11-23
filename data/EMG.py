from importlib.resources import path

import mne
import matplotlib.pyplot as plt
import numpy as np
import os
from datetime import datetime, timedelta
from collections import Counter
import pandas as pd
import antropy as ant

BASE_PATH = r"C:\\Users\\Jula\\Documents\\PWr\\2 stopień\\1 sem\\Zaawansowane metody analizy jednowymiarowych sygnałów biomedycznych\\"
BAD_CONTROL = ['n4', 'n8', 'n12', 'n14', 'n15', 'n16']

CONTROL = [
    f"{BASE_PATH}n{i}.edf"
    for i in range(1, 17)
    if f"n{i}" not in BAD_CONTROL
]
# INSOMNIA= [f"{BASE_PATH}ins{i}.edf" for i in range(1, 10)] tu z ins 5

BAD_INSOMNIA = ['ins5']

INSOMNIA = [
    f"{BASE_PATH}ins{i}.edf"
    for i in range(1, 10)
    if f"ins{i}" not in BAD_INSOMNIA # tu z ins5
]
LIST = CONTROL + INSOMNIA
LIST_DICT = {
    os.path.basename(path).split(".")[0]: path
    for path in LIST
}

def get_emg_signal(raw):
    ch_lower = [ch.lower() for ch in raw.ch_names]

    # przypadek standardowy: gotowy kanał różnicowy
    for ch in raw.ch_names:
        if 'emg' in ch.lower():
            return raw.get_data(picks=[ch])[0] # jednostka z uV na V

    if 'chin1' in ch_lower and 'chin2' in ch_lower: # dla n13 CHIN1 i CHIN2
        ch1 = raw.ch_names[ch_lower.index('chin1')]
        ch2 = raw.ch_names[ch_lower.index('chin2')]

        chin1 = raw.get_data(picks=[ch1])[0]
        chin2 = raw.get_data(picks=[ch2])[0]

        return chin1 - chin2

    raise ValueError(f"No EMG or CHIN1/CHIN2 channels found: {raw.ch_names}")

def check_sampling_frequency():
    for name, path in LIST_DICT.items():
        raw = mne.io.read_raw_edf(path, preload=True)
        fs = raw.info["sfreq"]
        print(name, "SAMPLING:", fs)
        
def plot_raw_signal(signal):
    
    raw = mne.io.read_raw_edf(signal, preload=True)
    EMG_signal = raw.get_data(picks=['EMG1-EMG2'])[0]

    raw.plot(picks=['EMG1-EMG2'])
    fs = raw.info['sfreq']

    time = np.arange(len(EMG_signal)) / fs

    plt.plot(time, EMG_signal)
    plt.ylim(-100, 100)
    plt.xlabel("Time [s]")
    plt.ylabel("Amplitude")
    plt.title("EMG signal")
    plt.show()
    
def sliding_window(signal, fs, window_sec=4, overlap=0.5):
    window_len = int(fs * window_sec)
    step = int(window_len * (1 - overlap))

    windows = []

    for start in range(0, len(signal) - window_len + 1, step):
        windows.append(signal[start:start + window_len])

    return np.array(windows)

def sample_entropy(signal, m=2, r=None):
    signal = np.asarray(signal)

    if r is None:
        r = 0.2 * np.std(signal)

    N = len(signal)

    if N <= m + 1 or r == 0:
        return np.nan

    def _phi(m):
        patterns = np.array([signal[i:i+m] for i in range(N - m + 1)])
        count = 0

        for i in range(len(patterns)):
            dist = np.max(np.abs(patterns - patterns[i]), axis=1)
            count += np.sum(dist <= r) - 1

        return count

    B = _phi(m)
    A = _phi(m + 1)

    if B == 0 or A == 0:
        return np.nan

    return -np.log(A / B)

def load_sleep_stages(txt_path):
    stage_map = {
        "W": "W", #wake
        "S0": "W", #wake
        "S1": "1", # light sleep weak transition
        "S2": "2", # light sleep low heart rate
        "S3": "N3", # deep sleep body self-repair
        "S4": "N3", # deep sleep body self-repair
        "R": "R", # REM sleep
        "REM": "R" # REM sleep
    }

    stages = []
    header = None

    with open(txt_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            parts = [p.strip() for p in line.split("\t")]

            if parts[0] == "Sleep Stage":
                header = parts
                continue

            if header is None:
                continue

            if len(parts) < len(header):
                continue

            try:
                stage_raw = parts[header.index("Sleep Stage")]
                time_str = parts[header.index("Time [hh:mm:ss]")]
                event = parts[header.index("Event")]
                duration = parts[header.index("Duration[s]")]
            except ValueError:
                continue

            if not event.startswith("SLEEP"):
                continue

            if duration != "30":
                continue

            stage = stage_map.get(stage_raw)
            if stage is None:
                continue

            stages.append((stage, time_str))

    return stages

def align_edf_to_txt(file_path, txt_path):
    """
    Oblicza offset między startem EDF a pierwszą epoką TXT.
    Zwraca próbki do przycięcia.
    """
    # czas startu EDF z nagłówka
    with open(file_path, 'rb') as f:
        h = f.read(256)
        date_str = h[168:176].decode('ascii').strip()  # dd.mm.yy
        time_str = h[176:184].decode('ascii').strip()  # hh.mm.ss
    
    day, month, year = date_str.split('.')
    hh, mm, ss = time_str.split('.')
    edf_start = datetime(2000 + int(year), int(month), int(day),
                         int(hh), int(mm), int(ss))
    
    # czas pierwszej epoki z TXT
    stages_with_time = load_sleep_stages(txt_path)

    if len(stages_with_time) == 0:
        raise ValueError(f"No sleep stages found in TXT file: {txt_path}")
    
    first_stage, first_time_str = stages_with_time[0]

    hh2, mm2, ss2 = first_time_str.split(':')
    txt_start = datetime(2000 + int(year), int(month), int(day),
                         int(hh2), int(mm2), int(ss2))
    
    # uwaga na przejście przez północ
    if txt_start < edf_start:
        txt_start += timedelta(days=1)
    
    offset_sec = (txt_start - edf_start).total_seconds()
    print(f"EDF start:       {edf_start}")
    print(f"TXT first epoch: {txt_start}")
    print(f"Offset:          {offset_sec:.1f}s ({offset_sec/60:.1f} min)")
    
    return offset_sec

def process_emg_full(file_path, txt_path=None, plot=False):
    raw = mne.io.read_raw_edf(file_path, preload=True, verbose=False)

    target_fs = 128
    if raw.info['sfreq'] != target_fs:
        raw.resample(target_fs)

    emg = get_emg_signal(raw)
    emg = np.abs(emg)
    emg = emg * 1e6  # z V na uV
    fs = raw.info['sfreq']

    if txt_path:
        offset_sec = align_edf_to_txt(file_path, txt_path)
        offset_samples = int(offset_sec * fs)
        emg = emg[offset_samples:]

        stages_full = load_sleep_stages(txt_path)
        stages = [s for s, _ in stages_full]
        n_epochs = min(len(emg) // int(fs * 30), len(stages))

        emg = emg[:n_epochs * int(fs * 30)]
        stages = stages[:n_epochs]
    else:
        n_epochs = len(emg) // int(fs * 30)
        emg = emg[:n_epochs * int(fs * 30)]
        stages = None

    windows = sliding_window(emg, fs)

    rms_list = []
    median_freqs = []
    entropy_list = []
    
    for window in windows:
        rms_list.append(np.sqrt(np.mean(window**2)))

        windowed = window * np.hamming(len(window))
        fft_vals = np.abs(np.fft.rfft(windowed))
        freqs = np.fft.rfftfreq(len(window), 1 / fs)
        power = fft_vals**2
        cumulative = np.cumsum(power)

        median_freq = freqs[np.where(cumulative >= np.sum(power) / 2)[0][0]]
        median_freqs.append(median_freq)
        entropy_list.append(ant.sample_entropy(window))

    rms_list = np.array(rms_list)
    median_freqs = np.array(median_freqs)
    entropy_list = np.array(entropy_list)

    if plot:
        step_sec = 2
        t = np.arange(len(rms_list)) * step_sec

        plt.figure()
        plt.plot(t, rms_list)
        plt.xlabel("Time [s]")
        plt.ylabel("RMS")
        plt.title("RMS in 4 s windows, 50% overlap")
        plt.show()

        plt.figure()
        plt.plot(t, median_freqs)
        plt.xlabel("Time [s]")
        plt.ylabel("Median frequency [Hz]")
        plt.title("Median frequency in 4 s windows, 50% overlap")
        plt.show()

    return np.nanmean(rms_list), np.nanmean(median_freqs), np.nanmean(entropy_list), stages


def emg_features_vs_sleep(file_path, txt_path):
    raw = mne.io.read_raw_edf(file_path, preload=True, verbose=False)

    target_fs = 128
    if raw.info['sfreq'] != target_fs:
        raw.resample(target_fs)

    emg = get_emg_signal(raw)
    emg = np.abs(emg)
    emg = emg * 1e6 # z V na uV
    fs = raw.info['sfreq']

    offset_sec = align_edf_to_txt(file_path, txt_path)
    offset_samples = int(offset_sec * fs)
    emg = emg[offset_samples:]

    stages_full = load_sleep_stages(txt_path)
    stages = [s for s, t in stages_full]

    epoch_len = int(fs * 30)
    n_epochs = min(len(emg) // epoch_len, len(stages))

    emg = emg[:n_epochs * epoch_len]
    epochs = emg.reshape(n_epochs, epoch_len)
    stages = stages[:n_epochs]

    rem_rms = []
    nrem_rms = []
    rem_entropy = []
    nrem_entropy = []

    for i, epoch in enumerate(epochs):
        rms = np.sqrt(np.mean(epoch**2))
        ent = ant.sample_entropy(epoch)

        if stages[i] == 'R':
            rem_rms.append(rms)
            rem_entropy.append(ent)

        elif stages[i] in ['1', '2', 'N3']:
            nrem_rms.append(rms)
            nrem_entropy.append(ent)

    return {
        "rem_rms": np.nanmean(rem_rms),
        "nrem_rms": np.nanmean(nrem_rms),
        "rem_entropy": np.nanmean(rem_entropy),
        "nrem_entropy": np.nanmean(nrem_entropy)
    }

def process_group(file_list):
    rms_list = []
    freq_list = []
    entropy_list = []

    for f in file_list:
        try:
            mean_rms, mean_freq, mean_entropy, _ = process_emg_full(f, plot=False)

            rms_list.append(mean_rms)
            freq_list.append(mean_freq)
            entropy_list.append(mean_entropy)

            print(f"Done: {f}")

        except Exception as e:
            print(f"Error in {f}: {e}")

    return rms_list, freq_list, entropy_list

def analyze_sleep_architecture(txt_path):
    stages_with_time = load_sleep_stages(txt_path)  # lista (stage, 'hh:mm:ss')
    
    if not stages_with_time:
        return None

    stages = [s for s, t in stages_with_time]
    
    # konwersja czasu — uwaga na przejście przez północ
    def parse_time(t_str, ref=None):
        t = datetime.strptime(t_str, '%H:%M:%S')
        if ref and t < ref:   # przeszło przez północ
            t += timedelta(days=1)
        return t

    times = []
    ref = None
    for _, t_str in stages_with_time:
        t = parse_time(t_str, ref)
        if ref is None:
            ref = t
        times.append(t)

    epoch_sec = 30
    
    # zlicz epoki per faza
    counts = Counter(stages)
    times_min = {s: (counts.get(s, 0) * epoch_sec) / 60 
                 for s in ['W', '1', '2', 'N3', 'R']}

    # latencja zasypiania — pierwsza epoka != W
    sleep_latency = None
    for i, s in enumerate(stages):
        if s != 'W':
            sleep_latency = i * epoch_sec / 60
            break

    # latencja REM
    rem_latency = None
    for i, s in enumerate(stages):
        if s == 'R':
            rem_latency = i * epoch_sec / 60
            break

    # przebudzenia po zaśnięciu
    awakenings = 0
    for i in range(1, len(stages)):
        if stages[i] == 'W' and stages[i-1] != 'W':
            awakenings += 1

    total_sleep = sum(v for k, v in times_min.items() if k != 'W')
    efficiency  = total_sleep / ((len(stages) * epoch_sec) / 60) * 100

    # czas trwania nagrania
    total_recording = (times[-1] - times[0]).total_seconds() / 60 + 0.5

    return {
        'times_min':         times_min,
        'sleep_latency_min': sleep_latency,
        'rem_latency_min':   rem_latency,
        'awakenings':        awakenings,
        'total_sleep_min':   total_sleep,
        'sleep_efficiency':  efficiency,
        'total_recording_min': total_recording,
        'n_epochs':          len(stages),
        'stages_sequence':   stages        # do dalszej analizy
    }
def build_results_table(file_list, group_name):
    rows = []

    for file_path in file_list:

        subject_id = os.path.basename(file_path).split(".")[0]
        txt_path = file_path.replace(".edf", ".txt")

        try:
            # --- główne cechy EMG ---
            mean_rms, mean_freq, mean_entropy, _ = process_emg_full(
                file_path,
                txt_path=None
            )

            # --- REM vs NREM ---
            sleep_features = safe_emg_features_vs_sleep(
                file_path,
                txt_path,
                subject_id
            )

            # --- architektura snu ---
            architecture = safe_analyze_sleep_architecture(txt_path, subject_id)

            if architecture is not None:

                rem_percent = (
                    architecture["times_min"]["R"] / architecture["total_recording_min"] * 100
                    if architecture["total_recording_min"] > 0 else np.nan
                )

                nrem_percent = (
                    (
                        architecture["times_min"]["1"] +
                        architecture["times_min"]["2"] +
                        architecture["times_min"]["N3"]
                    ) / architecture["total_recording_min"]* 100
                    if architecture["total_recording_min"] > 0 else np.nan
                )

                wake_percent = (
                    architecture["times_min"]["W"] /
                    architecture["total_recording_min"] * 100
                    if architecture["total_recording_min"] > 0 else np.nan
                )

                sleep_efficiency = architecture["sleep_efficiency"]
                awakenings = architecture["awakenings"]

            else:
                rem_percent = np.nan
                nrem_percent = np.nan
                wake_percent = np.nan
                sleep_efficiency = np.nan
                awakenings = np.nan
                
            row = {
                "ID": subject_id,
                "Group": group_name,

                "Mean_RMS_[uV]": mean_rms,
                "Median_Frequency_[Hz]": mean_freq,
                "Sample_Entropy_[-]": mean_entropy,

                "REM_RMS_[uV]": sleep_features["rem_rms"],
                "NREM_RMS_[uV]": sleep_features["nrem_rms"],

                "REM_Entropy_[-]": sleep_features["rem_entropy"],
                "NREM_Entropy_[-]": sleep_features["nrem_entropy"],

                "Sleep_Efficiency_[%]": sleep_efficiency,
                "Awakenings_[count]": awakenings,

                "REM_[%]": rem_percent,
                "NREM_[%]": nrem_percent,
                "Wake_[%]": wake_percent
            }

            rows.append(row)

            print(f"Processed: {subject_id}")

        except Exception as e:
            print(f"Error in {subject_id}: {e}")

    return pd.DataFrame(rows)

def safe_emg_features_vs_sleep(file_path, txt_path, subject_id):
    try:
        return emg_features_vs_sleep(file_path, txt_path)
    except Exception as e:
        print(f"Sleep features error in {subject_id}: {e}")
        return {
            "rem_rms": np.nan,
            "nrem_rms": np.nan,
            "rem_entropy": np.nan,
            "nrem_entropy": np.nan
        }


def safe_analyze_sleep_architecture(txt_path, subject_id):
    try:
        return analyze_sleep_architecture(txt_path)
    except Exception as e:
        print(f"Architecture error in {subject_id}: {e}")
        return None
    
if __name__ == "__main__":

    if __name__ == "__main__":
        import time
        start = time.perf_counter()

        df_insomnia = build_results_table(INSOMNIA, "Insomnia")
        df_control = build_results_table(CONTROL, "Control")
        results_df = pd.concat([df_insomnia, df_control], ignore_index=True)

        print(f"Total Python Execution Time: {time.perf_counter() - start:.2f} seconds")


    # check_sampling_frequency()
    # ins_rms, ins_freq, ins_entropy = process_group(INSOMNIA)
    # con_rms, con_freq, con_entropy = process_group(CONTROL)

    # mean_rms, mean_freq, mean_entropy, _ = process_emg_full(INSOMNIA[0], plot=True)

    # print("Insomnia RMS:")
    # print(f"Mean RMS: {mean_rms}, Mean Median Freq: {mean_freq}, Mean Entropy: {mean_entropy}")
    # rem, nrem = emg_vs_sleep(INSOMNIA[0], BASE_PATH + "ins1.txt")

    # print("REM:", rem)
    # print("NREM:", nrem)

    # plt.figure()
    # plt.boxplot([ins_rms, con_rms], labels=['Insomnia', 'Control'])
    # plt.title("Mean RMS comparison")
    # plt.show()

    # plt.figure()
    # plt.boxplot([ins_freq, con_freq], labels=['Insomnia', 'Control'])
    # plt.title("Median Frequency comparison")
    # plt.show()

    # plt.figure()
    # plt.boxplot([ins_entropy, con_entropy], labels=['Insomnia', 'Control'])
    # plt.title("Sample Entropy comparison")
    # plt.ylabel("Sample Entropy")
    # plt.show()        
            
    # features_sleep = emg_features_vs_sleep(INSOMNIA[0], BASE_PATH + "ins1.txt")

    # print("REM RMS:", features_sleep["rem_rms"])
    # print("NREM RMS:", features_sleep["nrem_rms"])
    # print("REM Entropy:", features_sleep["rem_entropy"])
    # print("NREM Entropy:", features_sleep["nrem_entropy"])        
    
    # plt.figure()
    # plt.boxplot(
    #     [[features_sleep["rem_rms"]], [features_sleep["nrem_rms"]]],
    #     labels=['REM', 'NREM']
    # )
    # plt.title("EMG RMS: REM vs NREM")
    # plt.ylabel("RMS [a.u.]")
    # plt.show()

    # plt.figure()
    # plt.boxplot(
    #     [[features_sleep["rem_entropy"]], [features_sleep["nrem_entropy"]]],
    #     labels=['REM', 'NREM']
    # )
    # plt.title("Sample Entropy: REM vs NREM")
    # plt.ylabel("Sample Entropy")
    # plt.show()
    
    # raw = mne.io.read_raw_edf(BASE_PATH + "n13.edf", preload=False)
    # print(raw.ch_names)
        
        
    # stages = load_sleep_stages(BASE_PATH + "n13.txt")
    # print(len(stages))
    # print(stages[:5])
    
    # df_insomnia = build_results_table(INSOMNIA, "Insomnia")
    # df_control = build_results_table(CONTROL, "Control")

    # results_df = pd.concat(
    #     [df_insomnia, df_control],
    #     ignore_index=True
    # )
    
    # csv_path = BASE_PATH + "emg_results.csv"

    # results_df.to_csv(
    #     csv_path,
    #     index=False
    # )
    
    # raw = mne.io.read_raw_edf(BASE_PATH + "n13.edf", preload=False)
    # print(raw.ch_names)
    # print(raw._orig_units)
    
    # raw = mne.io.read_raw_edf(BASE_PATH + "n1.edf", preload=False)

    # print(raw.info)
    # print(raw._orig_units)

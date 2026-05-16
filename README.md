# thart-automata

A Python library for building THART-n automata and extracting Markov transition matrices from discrete sequences. Designed for bioinformatics (DNA/RNA), but works on any categorical time-series — stock candles, symbolic sequences, sensor states, etc.

---

## Installation

```bash
pip install thart-automata
```

**Dependencies:** `numpy`, `biopython`, `yfinance`, `pandas`

---

## What it does

The THART automata takes a sequence of discrete symbols (encoded as integers `0` to `base-1`), runs them through a stack-based state machine, and produces a **Markov transition frequency matrix** — ready to export directly to R for further statistical analysis.

---

## Quickstart

The simplest workflow: build an automaton, feed it a sequence, get the transition matrix.

```python
import itertools
from thart_core import ThartAutomata

# --- 1. Define the state space for your base ---
base = 4  # e.g., base 4 for DNA (A, C, T, G -> 0, 1, 2, 3)

digit_alphabet = list(range(base))
State_list = []
for i in range(base):
    for p_tuple in itertools.permutations(digit_alphabet, i):
        State_list.append(list(p_tuple))

STATE_MAPPING = {}
for index, state in enumerate(State_list):
    key = "".join(map(str, state))
    STATE_MAPPING[key] = index

# --- 2. Create the automaton ---
automaton = ThartAutomata(base, State_list, STATE_MAPPING)

# --- 3. Feed it your sequence (integers 0 to base-1) ---
my_sequence = [0, 1, 2, 3, 0, 0, 1, 3, 2, 1]
automaton.execute_custom_sequence(my_sequence)

# --- 4. Export the transition matrix as R code ---
r_code = automaton.export_matrix_to_r()
print(r_code)
```

**Output** — paste directly into R:

```r
P_matrix <- matrix(c(0.333333, 0.000000, ...), nrow=9, byrow=FALSE)
rownames(P_matrix) <- c("[]", "[0]", "[1]", ...)
colnames(P_matrix) <- c("[]", "[0]", "[1]", ...)
# Total transitions: 9
```

---

## Preprocessors — converting real data to sequences

The package ships with three ready-made converters for common data sources.

---

### 1. DNA / Genomic sequences (NCBI)

Fetch a genome directly from NCBI and convert it to a base-4 integer sequence. You will be prompted for your NCBI email, an optional API key, an accession ID, and a permutation index (how A/C/T/G map to 0/1/2/3).

```python
from thart_core import convert_genome_sequence

# Prompts interactively for email, accession ID (e.g. "U00096.3"), and permutation index
sequence = convert_genome_sequence(base=4)

# Then run through the automaton as shown in Quickstart
automaton.execute_custom_sequence(sequence)
```

There are 24 permutations (1–24) of the A/C/T/G → 0/1/2/3 mapping. Permutation 1 maps `A=0, C=1, T=2, G=3`; the rest are all other orderings. Choose one consistently across experiments.

If you already have a local FASTA or digit file, use:

```python
from thart_core import convert_file_to_sequence

# Reads a plain-text file of digits, maps them mod base
sequence = convert_file_to_sequence("path/to/my_digits.txt", base=4)
```

---

### 2. Stock / financial OHLC data

Converts candlestick (OHLC) data into a base-16 sequence (values 0–15). Each candle is classified by its body size quartile (A/B/C/D → 0/4/8/12) and wick size relative to group medians (adds 0–3), giving a 16-symbol alphabet.

**From a ticker symbol** (fetches via Yahoo Finance):

```python
from thart_core import fetch_and_sequence_ticker

sequence = fetch_and_sequence_ticker("AAPL", period="1y", interval="1d")
print(sequence[:10])  # e.g., [3, 7, 12, 4, 0, 15, ...]
```

**From your own DataFrame** (any OHLC source):

```python
import pandas as pd
from thart_core.preprocessors import ohlc_to_sequence

# df must have columns: Open, High, Low, Close
df = pd.read_csv("my_ohlc_data.csv")
sequence = ohlc_to_sequence(df)
```

For OHLC data use `base=16` when setting up the state space.

---

### 3. Any custom sequence

If your data is already encoded as integers, pass it directly:

```python
automaton.execute_custom_sequence([0, 2, 1, 0, 3, 3, 1, 2])
```

Or use the interactive CLI helper for manual entry:

```python
from thart_core.automata import markov_analysis
markov_analysis()  # fully interactive: prompts for base, then sequence
```

---

## Full end-to-end example (genomics)

```python
import itertools
from thart_core import ThartAutomata, convert_genome_sequence

base = 4

# Build state space
digit_alphabet = list(range(base))
State_list = [
    list(p)
    for i in range(base)
    for p in itertools.permutations(digit_alphabet, i)
]
STATE_MAPPING = {"".join(map(str, s)): i for i, s in enumerate(State_list)}

print(f"State space: {len(State_list)} states")

# Fetch and convert genome (interactive prompts)
sequence = convert_genome_sequence(base=4)

if sequence:
    automaton = ThartAutomata(base, State_list, STATE_MAPPING)
    automaton.execute_custom_sequence(sequence)

    print(f"\nDistinct states visited: {len(automaton.distinct_states_log)}")
    print(f"Total transitions logged: {len(automaton.full_log) - 1}")

    r_code = automaton.export_matrix_to_r()
    with open("transition_matrix.R", "w") as f:
        f.write(r_code)
    print("Saved to transition_matrix.R")
```

---

## API reference

### `ThartAutomata(base, State_list, STATE_MAPPING)`

| Parameter | Type | Description |
|-----------|------|-------------|
| `base` | `int` | Number of symbols in the alphabet (e.g. 4 for DNA, 16 for OHLC) |
| `State_list` | `list[list[int]]` | Ordered list of all valid states |
| `STATE_MAPPING` | `dict[str, int]` | Maps state string keys to their index in `State_list` |

**Methods:**

| Method | Returns | Description |
|--------|---------|-------------|
| `execute_custom_sequence(seq)` | `None` | Feed a list of integers through the automaton |
| `export_matrix_to_r()` | `str` | Normalized transition probability matrix as R code |
| `push(x)` | `None` | Push a single symbol and log the resulting state |

**Attributes:**

| Attribute | Description |
|-----------|-------------|
| `full_log` | Every state visited (including repeats), in order |
| `distinct_states_log` | Unique states seen at least once |
| `stack` | Current internal stack state |

---

### Preprocessors

| Function | Source | Base |
|----------|--------|------|
| `convert_genome_sequence(base)` | NCBI (interactive) | 4 |
| `convert_file_to_sequence(path, base)` | Local digit file | any |
| `fetch_and_sequence_ticker(ticker, period, interval)` | Yahoo Finance | 16 |
| `ohlc_to_sequence(df)` | pandas OHLC DataFrame | 16 |

---

## Choosing your base

| Data type | Recommended base | Notes |
|-----------|-----------------|-------|
| DNA (A/C/T/G) | 4 | 24 permutation options for symbol mapping |
| RNA | 4 | Same as DNA |
| OHLC candlesticks | 16 | 4 body groups × 4 wick combinations |
| Binary signals | 2 | On/off, up/down |
| Amino acids | 20 | Custom encoding required |
| Custom categorical | N | Match N to your alphabet size |

---

## License

See [LICENSE](LICENSE).

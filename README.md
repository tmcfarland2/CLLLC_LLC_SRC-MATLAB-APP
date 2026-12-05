# Resonant Converter Analyzer (CLLLC / LLC / SRC)

A MATLAB app that analyzes the steady-state behavior of **CLLLC**, **LLC** and **series resonant (SRC)** converters. For the selected circuit it plots the stage angles and the average load current over a range of switching frequencies, and shows the tank waveforms, a data table and a text summary at one chosen frequency.

## Contents of this package

| File | Purpose |
|------|---------|
| `CLLLC_LLC_SRC.mlapp` | The MATLAB app (the graphical user interface). |
| `runAnalyzer.m` | Function called by the app's **Update** button. Reads the inputs, runs the analysis and updates the plots, table and text area of the selected tab. |
| `llc_sub_resonant.m`, `llc_super_resonant.m` | LLC calculation functions. |
| `clllc_sub_resonant.m`, `clllc_super_resonant.m` | CLLLC calculation functions. |
| `SRC_super_resonant.m` | SRC calculation function (super-resonant only). |
| `Resonant_Converter_Analyzer_User_Manual.docx` | Full user manual. |
| `README.md` | This file. |

All `.m` files and the `.mlapp` file must be in the same folder, or on the MATLAB path.

## Requirements

- **MATLAB R2024b or later.** The plot legends use the `IconColumnWidth` property (R2024b+). The tank-waveform subtitle needs R2020b+ and the plots use `tiledlayout` (R2019b+).
- The five calculation functions listed above.

## Quick start

1. Copy all files to one folder.
2. In MATLAB, set that folder as the current folder (or add it to the path).
3. Start the app: right-click `CLLLC_LLC_SRC.mlapp` in the Current Folder browser and choose **Run**, or open it in App Designer and click **Run**. You can also type `CLLLC_LLC_SRC` in the Command Window.
4. Choose the circuit, enter the inputs and click **Update**.

## Inputs

| Field | Unit | Notes |
|-------|------|-------|
| Circuit (drop-down) | – | CLLLC Analyzer, LLC Analyzer or SRC Analyzer. |
| Input Voltage (U1) | V | Greater than 0. |
| Output Voltage (U2) | V | Greater than 0. |
| k = Lm/L1 | – | Greater than 0 for CLLLC and LLC. Ignored by the SRC. |
| Gain / ILoad option | – | Selects the x-axis of the Average Load Current plot: ωsw, or VC + IL·Zo at the start of θ2. |
| Zo | Ω | Characteristic impedance. Greater than 0. |
| ωo | rad/s | Resonant angular frequency. Greater than 0. Accepts expressions such as `2*pi*100e3`. |
| Waveform ωsw | ωsw/ωo | Normalized frequency for the tank waveforms. Greater than 0 and inside the range where a solution exists. Accepts expressions. |

The voltage ratio **M = U2/U1** selects the calculation automatically:

| Circuit | M > 1 | M < 1 |
|---------|-------|-------|
| CLLLC | sub-resonant | super-resonant |
| LLC | sub-resonant | super-resonant |
| SRC | not supported | super-resonant |

## Results

Each circuit has its own tab. Running an analysis updates only the tab of the selected circuit.

- **Stage Angles:** θ1, θ2, θ3 on one graph versus ωsw/ωo, with a marker ("Wave") at the waveform frequency.
- **Average Load Current:** ILoad in amperes, with a marker at the waveform frequency.
- **Tank Waveforms:** inductor current(s), capacitor voltage(s) and the bridge voltages Vab and Vcd over one switching period. The subtitle shows ωsw/ωo and fsw.
- **Data table:** one row per valid frequency point with ωsw, LL mode, θ1–θ3, ILoad and VC + IL·Zo at the start of θ2.
- **Text area:** inputs, stage angles, average load current and the initial conditions of the displayed waveform.

Conversions from base units: current I = J·U1/Zo, voltage V = M·U1 (M here is the calculated voltage variable, not U2/U1), time in seconds = radians/ωo.

## Status messages

| Message | Meaning |
|---------|---------|
| Calculating... | The analysis is running. |
| *(empty)* | Finished successfully. |
| invalid input | An input cannot be used (empty, non-numeric, zero or negative, M = 1, SRC with M ≥ 1, or no solution). The tab is cleared. If an unexpected error occurred, MATLAB prints a warning with details in the Command Window. |
| w out of range | The requested ωsw is outside the range with a solution. The sweep plots and table are shown without markers; the tank waveforms and text area are cleared. |

## Notes and assumptions

- M = 1 is not covered by the sub- or super-resonant calculations and is reported as "invalid input". The SRC accepts only M < 1.
- The waveform is drawn at the sweep point closest to the requested ωsw. The text area shows both values.
- `runAnalyzer.m` expects the text area of each tab to be named `TextArea` (with suffix `_2` for LLC and `_3` for SRC). If your app uses another name, change the `TEXTAREA` handle in the code.
- The Gain / ILoad drop-down selects the voltage x-axis when its text contains "gain", "VC" or "Zo" (not case-sensitive); otherwise ωsw is used. Adjust the `USEVOLTAGEAXIS` line if your item names differ.
- The three plot panels of each tab should contain only the plots: their contents are deleted whenever the tab is cleared.

## Troubleshooting

| Problem | Likely cause and fix |
|---------|----------------------|
| Error mentioning `IconColumnWidth` | MATLAB is older than R2024b. Upgrade MATLAB. |
| Error mentioning `title` or a subtitle | MATLAB is older than R2020b. Upgrade MATLAB. |
| "Undefined function" for a calculation function | One of the five calculation files is missing from the folder or path. |
| "invalid input" with valid-looking values | Check that U2 ≠ U1, that the SRC has U2 < U1, and that every field contains one positive number. |
| "w out of range" | Pick a Waveform ωsw inside the range shown by the stage-angle curves. |

## More information

See `Resonant_Converter_Analyzer_User_Manual.docx` for a full description of the interface, the results and a worked example.

## License

This project is licensed under the MIT License.

```
MIT License

Copyright (c) 2026 Thomas McFarland

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
For any comments or questions contact: Thomas McFarland at tmcfarland2@wisc.edu
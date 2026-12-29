# Name the phases in a measured XRD pattern

`identify_phases` takes a measured powder pattern and the elements in the sample, and names the phases, including
mixtures. It uses [Dara](https://github.com/CederGroupHub/dara) with structures from the Materials Project.

**It is experimental.** It was right for 18 of 20 known mixtures, all measured on one kind of instrument. Treat its
answer as a suggestion to check.

- [Set it up](#set-it-up)
- [Use it](#use-it)
- [Read the answer](#read-the-answer)
- [How we tested it](#how-we-tested-it)
- [What we found](#what-we-found)
- [What is not known yet](#what-is-not-known-yet)

## Set it up

It is an optional extra, because it needs about 1 GB. In your assistant's settings, change the value after `"--from"`:

```json
"args": ["--from", "materials-project-mcp[xrd] @ git+https://github.com/benedictdebrah/materials-project-mcp", "materials-project-mcp"]
```

From a clone, run `uv sync --extra xrd` instead. The Docker image does not include it.

The first search also downloads BGMN, the program that does the fitting, from Dara's website. BGMN is not part of this
project. Dara's authors have permission to distribute it, so check its terms before any use beyond research.

## Use it

> The pattern of my sample is in /home/me/xrd/sample7.xrdml. It was made in air from ZnO and In2O3. Which phases are in it?

- **File:** `.xrdml`, `.raw`, `.rasx`, or `.xy` (text with two columns, 2θ in degrees and intensity).
- **Elements:** list every element that can be there. Add O, C and H if oxides, carbonates or hydroxides are possible.
  A phase with an element that you did not list cannot be found.
- **Metals:** in a sample with oxygen, pure elements, alloys and carbides are left out. If yours was reduced or contains
  metal, say so, and the assistant can include them.
- **Radiation:** copper is assumed. Say so if your tube is Co, Cr, Fe or Mo.
- **Instrument:** a Malvern Panalytical Aeris is assumed. If you have another one, ask the assistant for the list of
  instruments and choose the closest.
- **Time:** usually one to six minutes, using all processor cores. The assistant is told to ask again until it is done.

The pattern stays on your computer. Only the list of elements is sent to the Materials Project, but your assistant sees
the file name and the answer.

## Read the answer

| Part | Meaning |
|---|---|
| Most likely | The combination that fits best |
| Could also be | Structures too similar to tell apart from this pattern |
| Estimated amount | Share by weight of the named phases only. Amorphous material is not counted |
| Rwp | How far the fit is from the measurement. Low is better, but **a low value does not prove the answer** |
| Other answers that fit | Combinations that fit nearly as well. Rule them out with what you know |
| Poorly explained peaks | Peaks the fit misses by more than 5% of the strongest one. They can mean a missing phase or element |

Check the plot too: the difference line should be nearly flat. Then ask whether the phases make sense for how the sample was
made.

## How we tested it

Dara comes with measured patterns of 20 powder mixtures of known content: ten with two phases and ten with three. We gave
only the pattern and the elements, and counted an answer as right if it named every phase and no others.

We compared with Materials Project structures that have been seen experimentally and lie within 0.1 eV/atom of the hull.
Polymorphs were not checked separately, because the dataset does not name them.

| Measure | Cells may differ by 1% | By 3% | By 3%, no metals or carbides | The finished tool |
|---|---|---|---|---|
| Right | 13 of 20 | 15 of 20 | 18 of 20 | 18 of 20 |
| Two phases | 9 of 10 | 8 of 10 | 10 of 10 | 10 of 10 |
| Three phases | 4 of 10 | 7 of 10 | 8 of 10 | 8 of 10 |
| Phases found | 44 of 50 | 46 of 50 | 48 of 50 | 47 of 50 |
| Named a phase that was not there | 3 of 20 | 4 of 20 | 2 of 20 | 2 of 20 |
| Typical time, on 4 processor cores | 105 s | 93 s* | 77 s* | 131 s |
| Slowest sample | 34 minutes | Stopped after more than an hour, counted as wrong | 7 minutes* | 6 minutes |

\* These two trials reused the peak positions found in the first one, which saves 2-30 s for most samples and 142 s for one. The computer
was also about 45% slower during the test of the finished tool, and its times include downloading the structures.

The finished tool also leaves out alloys, and does not use Ray (see below).

**These are the mixtures we used to choose the settings,** so other samples may well score lower.

## What we found

| Finding | What we did |
|---|---|
| Computed unit cells differ slightly from real ones, so with a 1% tolerance correct phases were missed | Allowed 3%. Three-phase mixtures went from 4 to 7 of 10 |
| Metals and a carbide were named in oxide powders | Left them out of samples that contain oxygen, unless asked for. The answer says so |
| Unexplained peaks do not tell right from wrong: three right answers had larger ones than both wrong answers | Only large ones are shown, with this warning |
| BGMN froze on Windows, because it shared an input channel with the search process | It gets its own. The tests now run Dara on Windows, macOS and Linux |
| A good fit does not prove the answer: the wrong answers had an Rwp of 10% and 11%, the right ones 5-18% | Every answer says this and lists other combinations |
| Amounts were typically within 4 percentage points of the weighed ones, but up to 14 off | They are shown as estimates |
| Both wrong answers are mixtures of TiO2 and NiO with a third compound. Dara named titanium oxides such as Ti4O5 that were not there | Open |
| Every fit fails with NumPy 2.4 and later, and Dara then stops with "division by zero" | The extra asks for an older NumPy, and the message says what went wrong |
| Dara finds the peaks of the same pattern again for every candidate, only to mark them in plots | Left out: 125 s instead of 504 s on one sample, with the same answer |
| Dara uses Ray, which on Linux opened ports on every network address and runs code it is sent | Replaced by Python's own processes, so no ports are open. It is as fast |
| Dara downloads BGMN once for every process at the same time, and not the version for Apple processors | We download it once, for the right system |
| A search can take minutes, but assistants often give up on a tool after one | It runs in its own process. The tool answers "still running" within 45 s, and asking again gives the result |

## What is not known yet

- How it does on samples and instruments other than these. We are looking for patterns of samples that have already been
  identified: [open an issue](https://github.com/benedictdebrah/materials-project-mcp/issues) if you can share some.
- How small an amount it can find. Every phase here made up at least 10% of its mixture by weight.
- How it does with solid solutions, strong preferred orientation, very broad peaks or amorphous material.

## Cite

If you use a result, cite Dara: Y. Fei et al., Chem. Mater. 38, 1364 (2026), https://doi.org/10.1021/acs.chemmater.5c02820.
Ask the assistant how to cite each Materials Project structure.

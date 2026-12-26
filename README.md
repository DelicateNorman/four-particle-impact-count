# Counting near-critical impacts in a line of four particles

The [15-page note](proof.pdf) poses a question about the maximum number of consecutive resolved impacts when the restitution coefficient approaches the critical value logarithmically slowly. We propose a logarithmic order bound and a proof that each ordinary trajectory terminates. The leading coefficient and proposed log-log correction are open here. For constant restitution the note includes a proposed resolution of the previously discussed four-body threshold problem.

## Running the checks

Run **sh run.sh** in this folder. Compare the result with output.txt. Tested with Python 3.12.3, SymPy 1.14.0 and python-flint 0.9.0. Leave Python assertions enabled. Run **python3 -B figure.py** with NumPy and Matplotlib to regenerate counts.png. Run pdfLaTeX twice on proof.tex with newtx installed.

## Word certificate

Run **python3 -B verify.py words.json**. Use a JSON list of six blocks corresponding to the six closed intervals in Section 3, in table order. Each block is a list of triples [word, i, j].

- A word is a string in the alphabet 0, 1, 2. Its letters identify the successive adjacent pairs from left to right. Listed words must involve all types and have length from 6 to the table window length.
- The two interior indices are integers with 0 < i < j < length minus one. They select two incoming speed rows. The first and last rows complete the four-row minor test.
- The verifier automatically adds the nine short exclusions of Section 2 and the left-right reflections of all listed words. Omit duplicates and their reflected copies.

The program rejects a failed polynomial sign test, an unsupported endpoint, or a surviving word core other than the four prescribed shifts in block zero and empty sets elsewhere. A certificate may omit redundant records. Acceptance verifies a sufficient obstruction and the final core. It does not test whether every retained word is physically realizable.

## Further files

- independent.py recomputes all signed minors by interpolating integer samples of **four particle velocities**. It uses depth-first enumeration for the word count.
- flight.py replays the exact rational example at restitution 1/5. Only its two displayed time summaries use floating point.
- constants.py checks polynomial identities, threshold enclosures and derived constants.
- controls.py tries 52 malformed or inadequate inputs. All must be rejected.
- audit.md summarizes checks and limitations. The development record is in log.md and actions.jsonl.

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, checks, programming, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).

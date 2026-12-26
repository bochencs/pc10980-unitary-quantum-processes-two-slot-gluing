# PC-10980: Building Finite Unitary Quantum Processes by Gluing Two-Slot Circuits

Complete structural characterization resolving OpenPhysics Commons problem **PC-10980** (*Structural characterization of unitary quantum processes with three or more slots*) via finite circuit-like syntheses of all and only completely valid $N$-slot unitary quantum processes.

## Main Results

1. **Recursive two-slot synthesis and explicit last-gate completion test (Theorem 1, §4):** Given a recursively constructed smaller process on $N-2$ slots plus sectors and first gates in finitely many calibration contexts, two finite matrix-algebra tests (linear image membership and divisibility of simple kernel block sizes by $i_j$, requiring no quantifier elimination) decide whether completion exists and explicitly parameterize all valid last gates as a connected compact orbit $G = (1 \otimes W_F) G_0 U_A U_B$ of exact real dimension $f^2 + \sum_{j,b} [n_b^2 - (n_b/i_j)^2]$. Includes an exact completion criterion for common residual orders (§4.7) and the full 70-dimensional Lugano completion family (§9.1).
2. **Symmetric non-recursive face-gluing synthesis (Theorem 2, §§5–6):** Exact characterization by orthogonal sums of two-slot ordered comb prefixes on faces matching single labelled input wires along shared lines, with minimal $i^2$ calibration probe labels (§8) and commutant sector decomposition (§7).
3. **Sharp balanced minimal-dimension threshold and unrestricted partial-wire completion (Theorem 3, §10):** For equal laboratory dimensions $d \ge 2$, proves $d \mid p$, strictly serial memoryless structure for all $N$ at $p = d$ (independent of the two-slot theorem) with an explicit cycle-free predecessor criterion for completing any subset of wires, and sharp threshold $p = 2d$ for processes without fixed causal order.

## Repository Contents

- `paper.pdf` and `paper/main.pdf` (`paper/main.tex`): Complete self-contained proof (§§1–11).
- `PROOF-10980.md`: Markdown source.
- `scripts/verify_10980.py` and `scripts/verify_completion_10980.py`: Standard-library Python checks verifying minimal calibration probe ranks for $(2,2)$ through $(6,2)$, all 64 Lugano probe tuples, 4,096 qubit face amplitudes, 64 deterministic interventions, Lugano wire algebras (dim 24, kernel dim 4) and image tests, and valid/image-failure/kernel-failure three-slot serial starts.
- `AI_TRAJECTORY.md` and `trace/session_trace.jsonl`: Sanitized AI-assisted research and verification record.
- `CITATION.cff` and `SHA256SUMS`: Citation metadata and SHA-256 checksums.

## Verification

```bash
python3 -B scripts/verify_10980.py
python3 -B scripts/verify_completion_10980.py
shasum -a 256 -c SHA256SUMS
```

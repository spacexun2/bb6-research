# Technical review of card 002

An independent Codex subagent reviewed the manuscript, the two TikZ circuits, the Lean witness, the Python verifier, and the cited source statements. This was an internal technical review before publication.

| Item | Independent check |
| --- | --- |
| Grouped-row lower bound | Reconstructed the argument and independently enumerated achievable OR supports. The four specified column outputs require at least six gates. The other three parts cost two, four, and three gates. |
| General lower bound | Found 12 separate one-hot switch witnesses and verified the connected-ancestor counting argument. The lower bound is 11. |
| Figures | Transcribed both sets of TikZ connections independently. The resulting 18- and 15-gate circuits agree with the edge function on all 4,096 inputs. |
| Lean | Rechecked the byte-identical witness from the pinned submission using Lean 4.36.0. The axiom audit reported `propext` and `Quot.sound`. |
| Sources | Confirmed the task's bound and baseline, the broader generator set in Pudlak, Rodl and Savicky, and the fan-in and size convention in Jukna and Sergeev. |

The reviewed proofs and figures passed. Following review, the manuscript specifies how ports of arity zero or one are treated, distinguishes the gate-operand check from the implied validity of the output, and names the prior graph model's specialization. The archive includes the source and build instructions for this witness. The paper's lower bounds have written proofs. The Lean certificate establishes the upper bound on the posted promise, and the full-domain edge-function check is independently executable in Python.

The review did not test a fresh Mathlib installation or determine the unrestricted exact minimum.

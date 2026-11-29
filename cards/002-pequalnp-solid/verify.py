"""Verify card 002's two circuits using only the Python standard library."""

from hashlib import sha256
from itertools import product
from pathlib import Path
import re


MATRIX = (
    (0, 1, 0, 0, 0, 1),
    (1, 1, 1, 1, 0, 0),
    (1, 1, 0, 1, 0, 0),
    (1, 1, 1, 0, 1, 0),
    (1, 1, 1, 0, 1, 0),
    (1, 1, 1, 1, 0, 0),
)
N = len(MATRIX)
INPUTS = 2 * N
MASK = 16498078690
LEAN_SHA256 = "0ac0cec4abec340c4c5b59a585f8076568d71148e5d78a2ffef6fae33e966d6b"

# Row wires are 0 through 5; column wires are 6 through 11.
BASELINE = (
    ("or", 7, 11),                            # Y0
    ("or", 6, 7), ("or", 13, 8), ("or", 14, 9),  # Y1
    ("or", 6, 7), ("or", 16, 9),             # Y2
    ("or", 6, 7), ("or", 18, 8), ("or", 19, 10), # Y3
    ("or", 1, 5), ("or", 3, 4),              # X1, X3
    ("and", 0, 12), ("and", 21, 15),
    ("and", 2, 17), ("and", 22, 20),
    ("or", 23, 24), ("or", 25, 26), ("or", 27, 28),
)


def read_lean_witness():
    path = Path(__file__).with_name("L_meta_66650.lean")
    source = path.read_bytes()
    if sha256(source).hexdigest() != LEAN_SHA256:
        raise ValueError("Unexpected bytes in the published Lean certificate")
    circuit = source.decode("utf-8").split("private def sharedPrefixCircuit", 1)[1]
    circuit = circuit.split("\nend PEqualNP.Outside", 1)[0]
    gates = tuple(
        (op, int(left), int(right))
        for op, left, right in re.findall(r"⟨\.(and|or), \[(\d+), (\d+)\]⟩", circuit)
    )
    output = int(re.search(r"\], (\d+)⟩", circuit)[1])
    return gates, output


def evaluate(gates, output, inputs):
    wires = list(inputs)
    for op, left, right in gates:
        a, b = wires[left], wires[right]
        wires.append(a and b if op == "and" else a or b)
    return wires[output]


def check_circuit(name, gates, output, expected_size):
    if len(gates) != expected_size or not 0 <= output < INPUTS + len(gates):
        raise ValueError(f"{name}: incorrect gate count or output number")
    for index, (op, left, right) in enumerate(gates, INPUTS):
        if op not in ("or", "and") or not (0 <= left < index and 0 <= right < index):
            raise ValueError(f"{name}: invalid gate at wire {index}")

    for i, j in product(range(N), repeat=2):
        inputs = tuple(k == i for k in range(N)) + tuple(k == j for k in range(N))
        if evaluate(gates, output, inputs) != MATRIX[i][j]:
            raise ValueError(f"{name}: wrong promised output at ({i}, {j})")
    edges = [(i, j) for i, j in product(range(N), repeat=2) if MATRIX[i][j]]
    for inputs in product((False, True), repeat=INPUTS):
        expected = any(inputs[i] and inputs[N + j] for i, j in edges)
        if evaluate(gates, output, inputs) != expected:
            raise ValueError(f"{name}: wrong full edge-function output at {inputs}")
    print(f"{name}: {len(gates)} gates, {N * N} promised inputs, "
          f"{2**INPUTS} edge-function inputs")


def main():
    encoded = sum(MATRIX[i][j] << (N * i + j) for i, j in product(range(N), repeat=2))
    if encoded != MASK:
        raise ValueError("The displayed matrix disagrees with the posted mask")
    for axis in (MATRIX, tuple(zip(*MATRIX))):
        for row in axis:
            if not any(a and not b for other in axis for a, b in zip(row, other)):
                raise ValueError("An input lacks the required monotonicity witness")
    print(f"Matrix mask {encoded}; {encoded.bit_count()} ones; all 12 input witnesses")
    check_circuit("Baseline", BASELINE, 29, 18)
    optimized, output = read_lean_witness()
    check_circuit("Shared", optimized, output, 15)


if __name__ == "__main__":
    main()

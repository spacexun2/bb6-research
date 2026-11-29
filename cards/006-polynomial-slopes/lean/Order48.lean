import Std

/-! Arithmetic certificate for the four primitive classes at order 48.
The real sine, exponential, and Lipschitz estimates are in the research note. -/

namespace Order48

private abbrev scale : Nat := 1000000000000
private abbrev piLower : Nat := 3141592653589
private abbrev piUpper : Nat := 3141592653590
private abbrev order : Nat := 48
private abbrev levelDen : Nat := 100000

def primitiveNumerators : List Nat :=
  (List.range order).filter fun a => a.gcd order == 1

def signedSquareClass (a : Nat) : List Nat :=
  primitiveNumerators.filter fun b =>
    primitiveNumerators.any fun u =>
      let r := (a * u * u) % order
      b == r || b == (order - r) % order

/-- All primitive numerators are covered, with the listed disjoint classes. -/
theorem primitiveClassPartition :
    [1, 5, 7, 11].map signedSquareClass =
      [[1, 23, 25, 47], [5, 19, 29, 43], [7, 17, 31, 41], [11, 13, 35, 37]] ∧
    primitiveNumerators = [1, 5, 7, 11, 13, 17, 19, 23, 25, 29, 31, 35, 37, 41, 43, 47] := by
  decide +kernel

def residueCounts (a : Nat) : List (Nat × Nat) :=
  let residues := (List.range order).map fun j => a * j * j % order
  (List.range order).filterMap fun r =>
    let multiplicity := residues.count r
    if multiplicity = 0 then none else some (r, multiplicity)

theorem residueTotals :
    [1, 5, 7, 11].map (fun a => ((residueCounts a).map Prod.snd).sum) =
      [48, 48, 48, 48] := by
  decide +kernel

private def oddDenominator (base : Nat) : Nat :=
  base ^ 25 * (List.range 13).foldl (fun acc j => acc * (2 * j + 1)) 1

private def atanNumerators (base : Nat) : Int × Int :=
  let den := oddDenominator base
  let sum := (List.range 12).foldl (fun acc j =>
    let k := 2 * j + 1
    let term : Int := Int.ofNat (den / (k * base ^ k))
    if j % 2 = 0 then acc + term else acc - term) (0 : Int)
  (sum, sum + Int.ofNat (den / (25 * base ^ 25)))

private def factorial (n : Nat) : Nat :=
  (List.range n).foldl (fun acc j => acc * (j + 1)) 1

/-- Rational inequalities used with Machin's identity and the sine remainder. -/
def analyticConstants : Prop :=
  let (lo5, hi5) := atanNumerators 5
  let (lo239, hi239) := atanNumerators 239
  let den5 : Int := Int.ofNat (oddDenominator 5)
  let den239 : Int := Int.ofNat (oddDenominator 239)
  Int.ofNat piLower * den5 * den239 <
    Int.ofNat scale * (16 * lo5 * den239 - 4 * hi239 * den5) ∧
  Int.ofNat scale * (16 * hi5 * den239 - 4 * lo239 * den5) <
    Int.ofNat piUpper * den5 * den239 ∧
  5 * piUpper < 16 * scale ∧
  scale * 8 ^ 19 < 5 ^ 19 * factorial 19

theorem analyticConstantsChecked : analyticConstants := by
  unfold analyticConstants
  decide +kernel

/-- Scaled bounds for a phase with positive denominator. Their relation to
the real chord length uses the degree-17 sine estimate in the note. -/
def chordBounds (numerator denominator : Nat) : Nat × Nat :=
  let r := numerator % denominator
  let angle := piLower * min r (denominator - r) / denominator
  let squared := angle * angle
  let (_, sum) := (List.range 8).foldl (fun (term, sum) j =>
    let k := 2 * (j + 1)
    let next := term * squared / (scale ^ 2 * k * (k + 1))
    let signed := Int.ofNat next
    (next, if j % 2 = 0 then sum - signed else sum + signed))
    (angle, Int.ofNat angle)
  ((2 * sum - 40).toNat, min (2 * scale) (2 * sum + 40).toNat)

/-- Numerators of the degree-128 exponential sum and its positive tail bound.

For x = n / d, after term k the running sum has denominator k! d^k.
Its numerator satisfies S_k = k d S_(k-1) + n^k. -/
private def exponentialBounds (level : Nat) : Nat × Nat × Nat :=
  let numerator := order * level
  let d := levelDen
  let (sum, den, power) := (List.range 128).foldl (fun (sum, den, power) j =>
    let step := (j + 1) * d
    let nextPower := power * numerator
    (step * sum + nextPower, step * den, nextPower)) (1, 1, 1)
  -- Use a common denominator for S_128 and twice the first omitted term.
  (sum * (129 * d), sum * (129 * d) + 2 * power * numerator, den * (129 * d))

def exponentialLowerScaled (level : Nat) : Nat :=
  let (lo, _, den) := exponentialBounds level
  lo * scale ^ order / den

def witnessProductScaled (a phase : Nat) : Nat :=
  (residueCounts a).foldl (fun prod (r, count) =>
    let lo := (chordBounds (phase * order + 1536 * r) (1536 * order)).1
    prod * lo ^ count) 1

def witnessBeats (a phase level : Nat) : Prop :=
  let (_, hi, den) := exponentialBounds level
  hi * scale ^ order < witnessProductScaled a phase * den

/-- The omitted exponential tail has ratio less than one half at these levels. -/
theorem exponentialTailRatios :
    2 * order * 32600 < 130 * levelDen ∧
    2 * order * 36898 < 130 * levelDen ∧
    2 * order * 36899 < 130 * levelDen := by
  decide +kernel

set_option maxRecDepth 4096 in
theorem winningWitness : witnessBeats 11 894 36898 := by
  unfold witnessBeats
  decide +kernel

/-- Integer bound for the real product on [index / cells, (index+1) / cells]
when index < cells, using the written chord and Lipschitz estimates.
The scale is scale^48 for the four residue histograms. -/
def cellUpper (residues : List (Nat × Nat)) (index cells : Nat) : Nat :=
  let center := (2 * index + 1) * order
  let radius := (piUpper + cells - 1) / cells
  let den := 2 * cells * order
  residues.foldl (fun prod (r, count) =>
    let hi := (chordBounds (center + 2 * cells * r) den).2
    prod * min (2 * scale) (hi + radius) ^ count) 1

/-- Accept a cell if its integer bound is small, or accept both dyadic children. -/
def checkUpper (residues : List (Nat × Nat)) (limit : Nat) :
    Nat → Nat → Nat → Bool
  | 0, index, cells => decide (cellUpper residues index cells < limit)
  | fuel + 1, index, cells =>
    if cellUpper residues index cells < limit then true
    else checkUpper residues limit fuel (index * 2) (cells * 2) &&
         checkUpper residues limit fuel (index * 2 + 1) (cells * 2)

def upperAt (a level : Nat) : Prop :=
  checkUpper (residueCounts a) (exponentialLowerScaled level) 19 0 1 = true

set_option maxRecDepth 4096 in
set_option maxHeartbeats 0 in
theorem otherClassOne : upperAt 1 32600 := by
  unfold upperAt
  decide +kernel

set_option maxRecDepth 4096 in
set_option maxHeartbeats 0 in
theorem otherClassFive : upperAt 5 32600 := by
  unfold upperAt
  decide +kernel

set_option maxRecDepth 4096 in
set_option maxHeartbeats 0 in
theorem otherClassSeven : upperAt 7 32600 := by
  unfold upperAt
  decide +kernel

set_option maxRecDepth 4096 in
set_option maxHeartbeats 0 in
theorem winningClassUpper : upperAt 11 36899 := by
  unfold upperAt
  decide +kernel

/-- An accepted tree covers any phase for a cell-membership predicate that
splits at dyadic midpoints. This isolates the coverage from the product estimate. -/
theorem acceptedCell {residues limit fuel index cells}
    (inside : Nat → Nat → Prop)
    (split : ∀ i n, inside i n →
      inside (i * 2) (n * 2) ∨ inside (i * 2 + 1) (n * 2))
    (hok : checkUpper residues limit fuel index cells = true)
    (hvalid : index < cells) (hin : inside index cells) :
    ∃ i n, i < n ∧ inside i n ∧ cellUpper residues i n < limit := by
  induction fuel generalizing index cells with
  | zero =>
    exact ⟨index, cells, hvalid, hin, of_decide_eq_true hok⟩
  | succ fuel ih =>
    by_cases hb : cellUpper residues index cells < limit
    · exact ⟨index, cells, hvalid, hin, hb⟩
    · have both : checkUpper residues limit fuel (index * 2) (cells * 2) = true ∧
          checkUpper residues limit fuel (index * 2 + 1) (cells * 2) = true := by
        simpa [checkUpper, hb] using hok
      rcases split index cells hin with hleft | hright
      · exact ih both.1 (by omega) hleft
      · exact ih both.2 (by omega) hright

/-- Membership of a rational phase p/d, expressed by cross multiplication. -/
def inCell (p d i n : Nat) : Prop :=
  i * d ≤ p * n ∧ p * n ≤ (i + 1) * d

theorem rationalSplit (p d i n : Nat) (h : inCell p d i n) :
    inCell p d (i * 2) (n * 2) ∨ inCell p d (i * 2 + 1) (n * 2) := by
  unfold inCell at *
  simp only [Nat.mul_two, Nat.add_mul, Nat.mul_add, Nat.one_mul] at *
  by_cases left : p * n + p * n ≤ i * d + i * d + d
  · exact Or.inl ⟨by omega, left⟩
  · exact Or.inr ⟨by omega, by omega⟩

/-- Every rational phase p/d in [0,1] lies in a cell that passes the
integer threshold comparison. -/
theorem rationalPhaseBound {a level} (h : upperAt a level)
    {p d : Nat} (hphase : 0 < d ∧ p ≤ d) :
    ∃ i n, i < n ∧ inCell p d i n ∧
      cellUpper (residueCounts a) i n < exponentialLowerScaled level := by
  apply acceptedCell (inCell p d) (rationalSplit p d) h (by decide)
  simpa [inCell] using hphase.2

#print axioms primitiveClassPartition
#print axioms residueTotals
#print axioms analyticConstantsChecked
#print axioms exponentialTailRatios
#print axioms winningWitness
#print axioms otherClassOne
#print axioms otherClassFive
#print axioms otherClassSeven
#print axioms winningClassUpper
#print axioms acceptedCell
#print axioms rationalPhaseBound

end Order48

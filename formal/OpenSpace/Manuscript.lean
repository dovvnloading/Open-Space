import Lean

/-! Exact finite-data claims for the December 2026 methodology manuscript.
The encoded records are derived evidence. Their astronomical meaning and the
Python adapter are not proved by these definitions. -/
namespace OpenSpace.Manuscript

def bit (p : Prop) [Decidable p] : Nat := if p then 1 else 0

def countIf (xs : List α) (p : α → Bool) : Nat := (xs.filter p).length

def addCounts (a b : List Nat) : List Nat := List.zipWith Nat.add a b

def sumRows (width : Nat) (f : α → List Nat) (xs : List α) : List Nat :=
  xs.foldl (fun acc x => addCounts acc (f x)) (List.replicate width 0)

def distinct (xs : List Nat) : List Nat :=
  xs.foldl (fun acc x => if acc.contains x then acc else x :: acc) []

/-- Codes 0..4: measured, candidate, prediction, correction, null. -/
def catalogSummary (xs : List Nat) : List Nat :=
  [xs.length, countIf xs (· == 0), countIf xs (· == 1),
   countIf xs (· == 2), countIf xs (· == 3), countIf xs (· == 4)]

structure FourWindow where
  minus : Option Nat
  literal : Option Nat
  shifted : Option Nat
  plus138 : Option Nat

def pairedDifference (w : FourWindow) : Option Int :=
  match w.literal, w.shifted with
  | some a, some b => some (Int.ofNat b - Int.ofNat a)
  | _, _ => none

def fourCounts (w : FourWindow) : List Nat :=
  match w.minus, w.literal, w.shifted, w.plus138 with
  | some a, some b, some c, some d => [1, a, b, c, d]
  | _, _, _, _ => [0, 0, 0, 0, 0]

/-- Exact sign of the usual median, including the even-length case.
If the positive and nonpositive halves have equal size, the two middle
order statistics are the least positive and greatest nonpositive values. -/
def positiveMedian (xs : List Int) : Bool :=
  let ps := xs.filter (fun x => decide (0 < x))
  let qs := xs.filter (fun x => decide (x ≤ 0))
  if qs.length < ps.length then true
  else if ps.length < qs.length then false
  else
    match ps, qs with
    | p :: pt, q :: qt => decide (0 < pt.foldl min p + qt.foldl max q)
    | _, _ => false

def nicerGroupSummary (xs : List FourWindow) : List Nat :=
  let diffs := xs.filterMap pairedDifference
  [xs.length, 1, bit (0 < diffs.length), if positiveMedian diffs then 1 else 0] ++
    sumRows 5 fourCounts xs

def nicerSummary (groups : List (List FourWindow)) : List Nat :=
  sumRows 9 nicerGroupSummary groups

structure ImageRow where
  nx : Nat
  ny : Nat
  px : Int
  py : Int
  inside : Bool
  offset : Nat
  modelResidual : Nat

/-- Projected pixel coordinates are stored in millipixels.
This checks their exact rectangular footprint, not the trigonometric WCS. -/
def roundedInside (r : ImageRow) : Bool :=
  decide (500 ≤ r.px ∧ r.px ≤ Int.ofNat r.nx * 1000 + 500 ∧
          500 ≤ r.py ∧ r.py ≤ Int.ofNat r.ny * 1000 + 500)

def nearEdge (r : ImageRow) : Prop :=
  (r.px - 500).natAbs ≤ 1 ∨
  (r.px - (Int.ofNat r.nx * 1000 + 500)).natAbs ≤ 1 ∨
  (r.py - 500).natAbs ≤ 1 ∨
  (r.py - (Int.ofNat r.ny * 1000 + 500)).natAbs ≤ 1

instance (r : ImageRow) : Decidable (nearEdge r) := by
  unfold nearEdge
  infer_instance

/-- Separations and empirical-model residuals are scaled by 100000,
in arcminutes and arcseconds respectively. The middle rank of the odd
693-row sample is checked by counting values below, equal to and above it. -/
def imageCounts (r : ImageRow) : List Nat :=
  [1, if r.inside then 0 else 1, bit (500000 < r.offset),
   bit (r.offset < 8877600), bit (r.offset = 8877600), bit (8877600 < r.offset),
   bit (17997642 < r.offset), bit (r.offset = 17997642),
   bit (2545 < r.modelResidual), bit (r.modelResidual = 2545),
   bit (roundedInside r ≠ r.inside), bit (nearEdge r)]

def imageSummary (xs : List ImageRow) : List Nat := sumRows 12 imageCounts xs

/-- A coordinate separated from both footprint edges by more than the
rounding error has unchanged membership under any allowed perturbation. -/
theorem manuscriptRoundedMembershipStable (p q lo hi e : Int)
    (he : 0 ≤ e) (hq : p - e ≤ q ∧ q ≤ p + e)
    (hl : p < lo - e ∨ lo + e ≤ p)
    (hh : p ≤ hi - e ∨ hi + e < p) :
    (lo ≤ p ∧ p ≤ hi) ↔ (lo ≤ q ∧ q ≤ hi) := by omega

#print axioms manuscriptRoundedMembershipStable

/-- Outcomes: 0 unsearchable, 1 miss, 2 hit. Residual code 3 = absent.
Observation and visit IDs are mapped injectively by the trusted adapter. -/
structure HoldRow where
  objectId : Nat
  visitId : Nat
  primary : Nat
  minus : Nat
  plus : Nat
  strictMask : Nat
  residual : Nat
  observedSign : Int
  modelSign : Int

def hitVisits (xs : List HoldRow) : Nat :=
  (distinct ((xs.filter (fun x => x.primary == 2)).map HoldRow.visitId)).length

def holdDetail (xs : List HoldRow) : List Nat :=
  [xs.length, (distinct (xs.map HoldRow.objectId)).length,
   (distinct (xs.map HoldRow.visitId)).length,
   countIf xs (fun x => x.primary == 2),
   countIf xs (fun x => x.primary != 0), hitVisits xs]

def outcomes (xs : List HoldRow) (f : HoldRow → Nat) : List Nat :=
  [countIf xs (fun x => f x == 2), countIf xs (fun x => f x == 1),
   countIf xs (fun x => f x == 0)]

def holdSummary (xs : List HoldRow) : List Nat :=
  [xs.length] ++ outcomes xs HoldRow.primary ++ outcomes xs HoldRow.minus ++
    outcomes xs HoldRow.plus ++ outcomes xs HoldRow.strictMask ++
    [bit (3 ≤ countIf xs (fun x => x.primary == 2) ∧ 2 ≤ hitVisits xs),
     countIf xs (fun x => x.residual != 3)] ++ outcomes xs HoldRow.residual ++
    [countIf xs (fun x => decide (x.residual ≠ 3 ∧
       x.observedSign * x.modelSign > 0)),
     countIf xs (fun x => decide (¬ ((x.primary = 2) ↔ (x.residual ≠ 3))))]

structure BenchmarkRow where
  eligible : Bool
  gaia : Bool
  lightModel : Bool
  anchored : Bool

def benchmarkCounts (r : BenchmarkRow) : List Nat :=
  [1, bit (r.eligible = true), bit (r.gaia = true),
   bit (r.lightModel = true), bit (r.anchored = true),
   bit ((r.anchored = true ∧ r.lightModel = false) ∨
        (r.lightModel = true ∧ r.gaia = false) ∨
        (r.gaia = true ∧ r.eligible = false))]

def benchmarkSummary (xs : List BenchmarkRow) : List Nat := sumRows 6 benchmarkCounts xs

structure ConfigRow where
  status : Nat
  gaia : Bool
  lightModel : Bool
  anchored : Bool
  prior : Bool
  quasar : Bool
  conflict : Bool

def configCounts (r : ConfigRow) : List Nat :=
  [1, bit (r.status = 0), bit (r.status = 1), bit (r.status = 2),
   bit (r.status = 3), bit (r.lightModel = true), bit (r.anchored = true),
   bit (r.anchored = true ∧ r.prior = false), bit (r.gaia = false),
   bit (r.anchored = true ∧
        (r.lightModel = false ∨ r.quasar = false ∨ r.conflict = true))]

def configSummary (xs : List ConfigRow) : List Nat := sumRows 10 configCounts xs

/-- The quoted 0.0085 is the four-decimal rounding of 2/235,
checked without division or floating-point arithmetic. -/
theorem manuscriptGaiaRecoveryRounded :
    (169 : Nat) * 235 ≤ 2 * 20000 ∧ 2 * 20000 < 171 * 235 := by decide

#print axioms manuscriptGaiaRecoveryRounded

end OpenSpace.Manuscript

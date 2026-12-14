import Lean

/-! A mathematical model of the unchanged TESS necessary-condition gate.

The model takes the deposited assessment scores and coverage decisions as inputs.
It does not prove the Python photometry, BLS search, floating-point arithmetic,
coverage extraction, provenance, source attribution, or planetary interpretation.
Acquiring a product and obtaining an assessable measurement are separate states.
-/
namespace OpenSpace.Tess

/-- An exact JSON decimal, represented without floating-point rounding. -/
structure Score where
  numerator : Int
  denominator : Nat
  deriving DecidableEq, BEq, Repr

structure Measurement where
  snr : Option Score
  supported : Nat
  covered : Option Nat
  deriving DecidableEq, BEq, Repr

def scoreAtLeast (score : Option Score) (threshold : Nat) : Prop :=
  match score with
  | none => False
  | some s => 0 < s.denominator ∧
      (threshold : Int) * (s.denominator : Int) ≤ s.numerator

instance (score : Option Score) (threshold : Nat) :
    Decidable (scoreAtLeast score threshold) := by
  cases score <;> unfold scoreAtLeast <;> infer_instance

def discoveryNecessary (d : Measurement) : Prop :=
  scoreAtLeast d.snr 7 ∧ 3 ≤ d.supported

instance (d : Measurement) : Decidable (discoveryNecessary d) := by
  unfold discoveryNecessary
  infer_instance

/-- The original numerical trigger, before any numerical veto or catalog review. -/
def twoSectorSignal (d v : Measurement) : Prop :=
  scoreAtLeast d.snr 7 ∧ scoreAtLeast v.snr 5 ∧
    3 ≤ min d.supported v.supported

instance (d v : Measurement) : Decidable (twoSectorSignal d v) := by
  unfold twoSectorSignal
  infer_instance

def qualifiedPair (discoveryCoverage validationCoverage : Bool)
    (d v : Measurement) : Prop :=
  discoveryCoverage = true ∧ validationCoverage = true ∧ twoSectorSignal d v

def availableDiscoveryNecessary : Option Measurement → Prop
  | none => False
  | some d => discoveryNecessary d

instance (d : Option Measurement) : Decidable (availableDiscoveryNecessary d) := by
  cases d <;> unfold availableDiscoveryNecessary <;> infer_instance

/-- Named controls always acquire validation. Exploration uses only discovery. -/
def fetchGate (control discoveryCoverage : Bool) (d : Option Measurement) : Prop :=
  control = true ∨
    (discoveryCoverage = true ∧ availableDiscoveryNecessary d)

instance (control coverage : Bool) (d : Option Measurement) :
    Decidable (fetchGate control coverage d) := by
  unfold fetchGate
  infer_instance

theorem signalRequiresDiscovery (d v : Measurement)
    (h : twoSectorSignal d v) : discoveryNecessary d := by
  exact ⟨h.1, Nat.le_trans h.2.2 (Nat.min_le_left _ _)⟩

/-- Applies to vetoed triggers as well as unvetoed passes. -/
theorem qualifiedPairForcesFetch (control dc vc : Bool) (d v : Measurement)
    (h : qualifiedPair dc vc d v) : fetchGate control dc (some d) := by
  exact Or.inr ⟨h.1, signalRequiresDiscovery d v h.2.2⟩

/-- No possible later-sector result can rescue a skipped exploration signal. -/
theorem skippedCannotQualify (control dc : Bool) (d : Measurement)
    (skipped : ¬ fetchGate control dc (some d)) :
    ∀ (vc : Bool) (v : Measurement), ¬ qualifiedPair dc vc d v := by
  intro vc v accepted
  exact skipped (qualifiedPairForcesFetch control dc vc d v accepted)

theorem namedControlAlwaysFetched (dc : Bool) (d : Option Measurement) :
    fetchGate true dc d := by
  exact Or.inl rfl

inductive PairOutcome where
  | belowThreshold
  | unvetoed
  | vetoed
  deriving DecidableEq, BEq, Repr

/-- Missing measurements remain absent, rather than becoming zero or failure. -/
def pairOutcome (d v : Option Measurement) (veto : Bool) : Option PairOutcome :=
  match d, v with
  | some first, some later =>
      some (if twoSectorSignal first later then
        if veto then .vetoed else .unvetoed
      else .belowThreshold)
  | _, _ => none

theorem missingValidationUnmeasured (d : Option Measurement) (veto : Bool) :
    pairOutcome d none veto = none := by
  cases d <;> rfl

def passes : List (Option PairOutcome) → Nat
  | [] => 0
  | x :: xs => (match x with
      | some .unvetoed | some .vetoed => 1
      | _ => 0) + passes xs

def failures : List (Option PairOutcome) → Nat
  | [] => 0
  | x :: xs => (match x with
      | some .belowThreshold => 1
      | _ => 0) + failures xs

def unmeasured : List (Option PairOutcome) → Nat
  | [] => 0
  | x :: xs => (match x with
      | none => 1
      | _ => 0) + unmeasured xs

theorem measurementAccounting (outcomes : List (Option PairOutcome)) :
    outcomes.length = passes outcomes + failures outcomes + unmeasured outcomes := by
  induction outcomes with
  | nil => rfl
  | cons x xs ih =>
      cases x with
      | none => simp [passes, failures, unmeasured] at *; omega
      | some result =>
          cases result <;> simp [passes, failures, unmeasured] at * <;> omega

theorem missingValidationAddsOnlyUnmeasured
    (d : Option Measurement) (veto : Bool) (rest : List (Option PairOutcome)) :
    passes (pairOutcome d none veto :: rest) = passes rest ∧
    failures (pairOutcome d none veto :: rest) = failures rest ∧
    unmeasured (pairOutcome d none veto :: rest) = unmeasured rest + 1 := by
  rw [missingValidationUnmeasured]
  simp [passes, failures, unmeasured, Nat.add_comm]

inductive RawDisposition where
  | belowDiscovery
  | insufficientDiscovery
  | insufficientCoverage
  | belowTwoSector
  | unvetoed
  | vetoed
  deriving DecidableEq, BEq, Repr

structure Product where
  tic : Nat
  sector : Nat
  sha256 : Nat
  bytes : Nat
  validCadences : Nat
  totalCadences : Nat
  deriving DecidableEq, BEq, Repr

structure Row where
  tic : Nat
  plannedTic : Nat
  control : Bool
  discoverySector : Nat
  validationSector : Nat
  discoveryCoverage : Bool
  discovery : Option Measurement
  validation : Option Measurement
  validationAcquired : Bool
  gateUsed : Bool
  recordedGate : Option Bool
  veto : Bool
  raw : RawDisposition
  sources : List Product
  deriving DecidableEq, BEq, Repr

def measurementWellFormed (measurement : Option Measurement) : Prop :=
  (match measurement with
  | none => true
  | some m => (match m.covered with
      | none => true
      | some count => decide (m.supported ≤ count)) &&
      match m.snr with
      | none => true
      | some s => decide (0 < s.denominator)) = true

instance (m : Option Measurement) : Decidable (measurementWellFormed m) := by
  unfold measurementWellFormed
  infer_instance

def rawCoherent (r : Row) : Prop :=
  match r.raw with
  | .belowTwoSector => r.validationAcquired = true ∧
      r.discoveryCoverage = true ∧
      pairOutcome r.discovery r.validation r.veto = some .belowThreshold
  | .unvetoed => r.validationAcquired = true ∧
      r.discoveryCoverage = true ∧
      pairOutcome r.discovery r.validation r.veto = some .unvetoed
  | .vetoed => r.validationAcquired = true ∧
      r.discoveryCoverage = true ∧
      pairOutcome r.discovery r.validation r.veto = some .vetoed
  | .belowDiscovery => r.validationAcquired = false ∧
      r.discoveryCoverage = true ∧ r.discovery.isSome = true ∧
      ¬ availableDiscoveryNecessary r.discovery ∧ r.validation = none
  | .insufficientDiscovery => r.validationAcquired = false ∧
      r.discoveryCoverage = false ∧ r.validation = none
  | .insufficientCoverage => r.validationAcquired = true ∧
      pairOutcome r.discovery r.validation r.veto = none

instance (r : Row) : Decidable (rawCoherent r) := by
  unfold rawCoherent
  cases r.raw <;> infer_instance

/-- The finite certificate checks encoded decisions against the same thresholds.
    The coverage Bool is a recorded/extracted input, not a proven time-span test. -/
def rowCorrect (r : Row) : Prop :=
  0 < r.tic ∧ r.tic = r.plannedTic ∧
  measurementWellFormed r.discovery ∧ measurementWellFormed r.validation ∧
  (r.validation.isSome = true → r.validationAcquired = true) ∧
  (r.sources.map Product.sector =
    if r.validationAcquired then [r.discoverySector, r.validationSector]
    else [r.discoverySector]) ∧
  r.sources.all (fun p => decide
    (p.tic = r.tic ∧ 0 < p.sha256 ∧ 0 < p.bytes ∧
      p.validCadences ≤ p.totalCadences)) = true ∧
  (if r.gateUsed then
      r.recordedGate = some (decide (fetchGate r.control r.discoveryCoverage r.discovery)) ∧
      r.recordedGate = some r.validationAcquired
    else r.recordedGate = none ∧ r.validationAcquired = true) ∧
  rawCoherent r

instance (r : Row) : Decidable (rowCorrect r) := by
  unfold rowCorrect
  infer_instance

structure Counts where
  exploration : Nat
  acquiredPairs : Nat
  measuredPairs : Nat
  discoveryOnly : Nat
  belowDiscovery : Nat
  insufficientDiscovery : Nat
  insufficientCoverage : Nat
  belowTwoSector : Nat
  unvetoed : Nat
  vetoed : Nat
  deriving DecidableEq, BEq, Repr

def explorationRows (rows : List Row) : List Row :=
  rows.filter (fun r => !r.control)

def countRaw (raw : RawDisposition) (rows : List Row) : Nat :=
  (rows.filter (fun r => r.raw == raw)).length

def summarize (allRows : List Row) : Counts :=
  let rows := explorationRows allRows
  ⟨rows.length,
   (rows.filter Row.validationAcquired).length,
   (rows.filter (fun r => r.discovery.isSome && r.validation.isSome)).length,
   (rows.filter (fun r => !r.validationAcquired)).length,
   countRaw .belowDiscovery rows, countRaw .insufficientDiscovery rows,
   countRaw .insufficientCoverage rows, countRaw .belowTwoSector rows,
   countRaw .unvetoed rows, countRaw .vetoed rows⟩

def allProducts (rows : List Row) : List Product := rows.flatMap Row.sources

/-- Deduplication happens inside Lean, including the repeated named control. -/
def uniqueProducts (rows : List Row) : List Product := (allProducts rows).eraseDups

def outcomes (rows : List Row) : List (Option PairOutcome) :=
  (explorationRows rows).map (fun r => pairOutcome r.discovery r.validation r.veto)

/-- Boolean reflection avoids constructing a quadratic tree of inequality proofs. -/
def distinctKeys {α : Type} [BEq α] : List α → Bool
  | [] => true
  | key :: rest => !rest.contains key && distinctKeys rest

theorem distinctKeysSound {α : Type} [BEq α] [LawfulBEq α] (keys : List α)
    (h : distinctKeys keys = true) : keys.Nodup := by
  induction keys with
  | nil => exact List.nodup_nil
  | cons key rest ih =>
      simp only [distinctKeys, Bool.and_eq_true, Bool.not_eq_true] at h
      apply List.nodup_cons.mpr
      exact ⟨by simpa using h.1, ih h.2⟩

#print axioms signalRequiresDiscovery
#print axioms qualifiedPairForcesFetch
#print axioms skippedCannotQualify
#print axioms namedControlAlwaysFetched
#print axioms missingValidationUnmeasured
#print axioms measurementAccounting
#print axioms missingValidationAddsOnlyUnmeasured
#print axioms distinctKeysSound

end OpenSpace.Tess

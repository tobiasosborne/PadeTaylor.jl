module

public import Mathlib
public import PadeTaylor.Geometry.Circle

/-!
# Targets and the finite cover test

A `Target` is a closed connected set together with the finitely many points a cover test
needs from it. `Target.covered_iff` and `Target.gain_iff` are the specifications of the Julia
functions `iscovered` and `extends`; `Target.exposed_insert` is the specification of `push!`.
`Target.ofPieces` builds a target from a boundary made of segments and circular arcs.
-/

open Set Metric Topology

@[expose] public noncomputable section

namespace PadeTaylor.Geometry

/-- A closed connected target with its test points.

* `marks` : corners, and at least one point of the target.
* `ends a ρ` : the points at which the circle `sphere a ρ` can enter or leave the target,
  apart from marks.
* `probes b R` : points that hit every component of `ball b R ∩ carrier`, apart from marks. -/
structure Target where
  carrier : Set ℂ
  isClosed : IsClosed carrier
  isPreconnected : IsPreconnected carrier
  marks : Set ℂ
  marks_sub : marks ⊆ carrier
  marks_nonempty : marks.Nonempty
  ends : ℂ → ℝ → Set ℂ
  ends_spec : ∀ a ρ, 0 < ρ → arcEnds carrier a ρ ⊆ marks ∪ ends a ρ
  probes : ℂ → ℝ → Set ℂ
  probes_spec : ∀ b R, Reaches (ball b R ∩ carrier) (marks ∪ probes b R)

theorem mem_frontier_of_closure {P T : Set ℂ} {x : ℂ} (hx : x ∈ T) (h : x ∈ closure (P \ T)) :
    x ∈ frontier T := by
  rw [frontier_eq_closure_inter_closure]
  refine ⟨subset_closure hx, closure_mono ?_ h⟩
  rintro y ⟨-, hy⟩
  exact hy

theorem Reaches.mono {Y S S' : Set ℂ} (h : Reaches Y S) (hS : S ⊆ S') : Reaches Y S' :=
  fun x hx => by
    obtain ⟨K, h1, h2, h3, h4⟩ := h x hx
    exact ⟨K, h1, h2, h3, h4.mono (inter_subset_inter_right _ hS)⟩

namespace Target

variable {ι : Type*} (T : Target) (c : ι → ℂ) (r : ι → ℝ)

/-- The test points of a family of discs: marks, the point at angle zero of every circle,
where circles enter or leave the target, and where two different circles cross. -/
def coverTests : Set ℂ :=
  T.marks ∪ (⋃ i, {c i + (r i : ℂ)}) ∪ (⋃ i, T.ends (c i) (r i)) ∪
    ⋃ i, ⋃ j, ⋃ (_ : sphere (c i) (r i) ≠ sphere (c j) (r j)),
      sphere (c i) (r i) ∩ sphere (c j) (r j)

variable {T c r}

theorem mem_coverTests {t : ℂ} : t ∈ T.coverTests c r ↔
    t ∈ T.marks ∨ (∃ i, t = c i + (r i : ℂ)) ∨ (∃ i, t ∈ T.ends (c i) (r i)) ∨
      ∃ i j, sphere (c i) (r i) ≠ sphere (c j) (r j) ∧ t ∈ sphere (c i) (r i) ∧
        t ∈ sphere (c j) (r j) := by
  simp only [coverTests, Set.mem_union, mem_iUnion, mem_singleton_iff, mem_inter_iff, exists_prop,
    or_assoc]

theorem ends_sub_coverTests (hr : ∀ i, 0 < r i) (i : ι) :
    arcEnds T.carrier (c i) (r i) ⊆ T.coverTests c r := fun x hx => by
  rw [mem_coverTests]
  rcases T.ends_spec _ _ (hr i) hx with h | h
  · exact Or.inl h
  · exact Or.inr (Or.inr (Or.inl ⟨i, h⟩))

variable [Finite ι]

/-- **The cover test.** A target is covered by finitely many open discs exactly when its test
points are. -/
theorem covered_iff (hr : ∀ i, 0 < r i) :
    T.carrier ⊆ cover c r ↔ ∀ t ∈ T.coverTests c r, t ∈ T.carrier → t ∈ cover c r := by
  have h := gate_subset_iff_tests (c := c) (r := r) (T := T.carrier) (G := univ)
    (S := T.coverTests c r) T.isClosed ?_ ?_ ?_ ?_
  · simpa using h
  · intro x hx
    obtain ⟨s, hs⟩ := T.marks_nonempty
    exact ⟨T.carrier, by simp, T.isPreconnected, hx.2, s, T.marks_sub hs,
      mem_coverTests.2 (Or.inl hs)⟩
  · intro i
    rw [inter_univ]
    refine (reaches_sphere (hr i).le).mono ?_
    rintro _ rfl
    exact mem_coverTests.2 (Or.inr (Or.inl ⟨i, rfl⟩))
  · intro i
    exact inter_subset_left.trans (ends_sub_coverTests hr i)
  · rintro i j hij t ⟨⟨h1, h2⟩, -⟩
    exact mem_coverTests.2 (Or.inr (Or.inr (Or.inr ⟨i, j, hij, h1, h2⟩)))

/-- The extra test points of the gain query for the candidate `ball b R`: the probes of the
target and, on every circle, the point nearest to `b`. -/
def gainTests (T : Target) (c : ι → ℂ) (r : ι → ℝ) (b : ℂ) (R : ℝ) : Set ℂ :=
  T.probes b R ∪ ⋃ i, {near (c i) (r i) b}

/-- **The gain test.** A candidate disc adds nothing to the cover of the target exactly when
the test points of the family and the test points of the query that lie in the candidate and
in the target are covered already. -/
theorem gain_iff (hr : ∀ i, 0 < r i) (b : ℂ) (R : ℝ) :
    ball b R ∩ T.carrier ⊆ cover c r ↔
      ∀ t ∈ T.coverTests c r ∪ T.gainTests c r b R, t ∈ ball b R ∩ T.carrier → t ∈ cover c r := by
  refine gate_subset_iff_tests (c := c) (r := r) T.isClosed ?_ ?_ ?_ ?_
  · refine (T.probes_spec b R).mono ?_
    rintro t (h | h)
    · exact Or.inl (mem_coverTests.2 (Or.inl h))
    · exact Or.inr (Or.inl h)
  · intro i
    refine (reaches_sphere_inter_ball (hr i).le).mono ?_
    rintro _ rfl
    exact Or.inr (Or.inr (mem_iUnion.2 ⟨i, rfl⟩))
  · intro i
    exact inter_subset_left.trans ((ends_sub_coverTests hr i).trans subset_union_left)
  · rintro i j hij t ⟨⟨h1, h2⟩, -⟩
    exact Or.inl (mem_coverTests.2 (Or.inr (Or.inr (Or.inr ⟨i, j, hij, h1, h2⟩))))

/-- **Cover test for thin targets** (points, segments): crossings and base points of the
circles are not needed when `ends` is the whole of `sphere a ρ ∩ carrier`. -/
theorem covered_iff_thin (hthin : ∀ i, sphere (c i) (r i) ∩ T.carrier ⊆ T.ends (c i) (r i)) :
    T.carrier ⊆ cover c r ↔
      ∀ t ∈ T.marks ∪ ⋃ i, T.ends (c i) (r i), t ∈ T.carrier → t ∈ cover c r := by
  have h := gate_subset_iff_tests_thin (c := c) (r := r) (T := T.carrier) (G := univ)
    (S := T.marks ∪ ⋃ i, T.ends (c i) (r i)) ?_ ?_
  · simpa using h
  · intro x hx
    obtain ⟨s, hs⟩ := T.marks_nonempty
    exact ⟨T.carrier, by simp, T.isPreconnected, hx.2, s, T.marks_sub hs, Or.inl hs⟩
  · rintro i t ⟨h1, -, h2⟩
    exact Or.inr (mem_iUnion.2 ⟨i, hthin i ⟨h1, h2⟩⟩)

/-- **Gain test for thin targets.** -/
theorem gain_iff_thin (hthin : ∀ i, sphere (c i) (r i) ∩ T.carrier ⊆ T.ends (c i) (r i))
    (b : ℂ) (R : ℝ) :
    ball b R ∩ T.carrier ⊆ cover c r ↔
      ∀ t ∈ (T.marks ∪ ⋃ i, T.ends (c i) (r i)) ∪ T.probes b R,
        t ∈ ball b R ∩ T.carrier → t ∈ cover c r := by
  refine gate_subset_iff_tests_thin (c := c) (r := r) ?_ ?_
  · refine (T.probes_spec b R).mono ?_
    rintro t (h | h)
    · exact Or.inl (Or.inl h)
    · exact Or.inr h
  · rintro i t ⟨h1, -, h2⟩
    exact Or.inl (Or.inr (mem_iUnion.2 ⟨i, hthin i ⟨h1, h2⟩⟩))

omit [Finite ι] in
/-- A union of targets is covered when each of them is: the Julia code treats a polyline, a
neighbourhood of a polyline, a finite point set and any other union piece by piece. -/
theorem iUnion_covered_iff {κ : Type*} (P : κ → Target) :
    (⋃ k, (P k).carrier) ⊆ cover c r ↔ ∀ k, (P k).carrier ⊆ cover c r := iUnion_subset_iff

/-! ### Insertion -/

/-- The uncovered test points. The target is covered exactly when there are none. -/
def exposed (T : Target) (c : ι → ℂ) (r : ι → ℝ) : Set ℂ :=
  {t ∈ T.coverTests c r | t ∈ T.carrier ∧ t ∉ cover c r}

theorem covered_iff_exposed_eq_empty (hr : ∀ i, 0 < r i) :
    T.carrier ⊆ cover c r ↔ T.exposed c r = ∅ := by
  rw [covered_iff hr, eq_empty_iff_forall_notMem]
  simp only [exposed, mem_ofPred_eq, not_and, not_not]

/-- The family `c, r` with the disc `ball b R` added. -/
def addC (c : ι → ℂ) (b : ℂ) : Option ι → ℂ := fun o => o.elim b c
@[inherit_doc addC] def addR (r : ι → ℝ) (R : ℝ) : Option ι → ℝ := fun o => o.elim R r

/-- The test points that a new disc brings: those on its own circle. -/
def newTests (T : Target) (c : ι → ℂ) (r : ι → ℝ) (b : ℂ) (R : ℝ) : Set ℂ :=
  {b + (R : ℂ)} ∪ T.ends b R ∪
    ⋃ i, ⋃ (_ : sphere (c i) (r i) ≠ sphere b R), sphere (c i) (r i) ∩ sphere b R

omit [Finite ι] in
theorem cover_add (b : ℂ) (R : ℝ) : cover (addC c b) (addR r R) = ball b R ∪ cover c r := by
  ext x; simp [cover, addC, addR, Option.exists]

omit [Finite ι] in
theorem coverTests_add (b : ℂ) (R : ℝ) :
    T.coverTests (addC c b) (addR r R) = T.coverTests c r ∪ T.newTests c r b R := by
  ext t
  simp only [Set.mem_union, mem_coverTests, newTests, Option.exists, addC, addR, Option.elim,
    mem_iUnion, mem_singleton_iff, mem_inter_iff, exists_prop]
  constructor
  · rintro (h | (h | h) | (h | h) | (h | h) | ⟨i, h | h⟩)
    all_goals try tauto
    exact Or.inl (Or.inr (Or.inr (Or.inr ⟨i, h⟩)))
  · rintro ((h | h | h | ⟨i, h⟩) | (h | h) | ⟨i, h⟩)
    all_goals try tauto
    · exact Or.inr (Or.inr (Or.inr (Or.inr ⟨i, Or.inr h⟩)))
    · exact Or.inr (Or.inr (Or.inr (Or.inr ⟨i, Or.inl h⟩)))

omit [Finite ι] in
/-- **Insertion.** After a disc is added, the uncovered test points are the old ones outside
the new disc and the uncovered ones on the new circle. Nothing else is recomputed. -/
theorem exposed_insert (b : ℂ) (R : ℝ) :
    T.exposed (addC c b) (addR r R) =
      (T.exposed c r \ ball b R) ∪
        {t ∈ T.newTests c r b R | t ∈ T.carrier ∧ t ∉ cover c r ∧ t ∉ ball b R} := by
  ext t
  simp only [exposed, coverTests_add, cover_add, mem_ofPred_eq, Set.mem_union, Set.mem_sdiff]
  tauto

end Target

/-! ### Targets bounded by segments and arcs -/

/-- An arc piece: a closed part `γ` of the circle with centre `a` and radius `ρ`. -/
structure Arc where
  a : ℂ
  ρ : ℝ
  γ : Set ℂ

/-- The target whose boundary is made of the segments `segs` and the arcs `arcs`. The marks
have to contain the ends of the arcs. -/
def Target.ofPieces (carrier : Set ℂ) (hcl : IsClosed carrier) (hpre : IsPreconnected carrier)
    (marks : Set ℂ) (hmarks : marks ⊆ carrier) (hne : marks.Nonempty)
    (segs : List (ℂ × ℂ)) (arcs : List Arc)
    (hseg : ∀ s ∈ segs, segment ℝ s.1 s.2 ⊆ carrier)
    (harc : ∀ A ∈ arcs, 0 < A.ρ ∧ IsClosed A.γ ∧ A.γ ⊆ sphere A.a A.ρ ∧ A.γ ⊆ carrier ∧
      arcEnds A.γ A.a A.ρ ⊆ marks)
    (hfr : frontier carrier ⊆ (⋃ s ∈ segs, segment ℝ s.1 s.2) ∪ ⋃ A ∈ arcs, A.γ) : Target where
  carrier := carrier
  isClosed := hcl
  isPreconnected := hpre
  marks := marks
  marks_sub := hmarks
  marks_nonempty := hne
  ends a ρ := {x ∈ sphere a ρ | (∃ s ∈ segs, x ∈ segment ℝ s.1 s.2) ∨
    ∃ A ∈ arcs, sphere A.a A.ρ ≠ sphere a ρ ∧ x ∈ A.γ}
  ends_spec := by
    rintro a ρ - x ⟨⟨hxs, hxT⟩, hxc⟩
    have hxf : x ∈ frontier carrier := mem_frontier_of_closure (hxT) hxc
    rcases hfr hxf with h | h
    · simp only [mem_iUnion, exists_prop] at h
      exact Or.inr ⟨hxs, Or.inl h⟩
    · simp only [mem_iUnion, exists_prop] at h
      obtain ⟨A, hA, hxA⟩ := h
      by_cases hs : sphere A.a A.ρ = sphere a ρ
      · refine Or.inl ((harc A hA).2.2.2.2 ⟨⟨hs ▸ hxs, hxA⟩, ?_⟩)
        rw [hs]
        exact closure_mono (sdiff_subset_sdiff_right (harc A hA).2.2.2.1) hxc
      · exact Or.inr ⟨hxs, Or.inr ⟨A, hA, hs, hxA⟩⟩
  probes b _ := {b} ∪ (⋃ s ∈ segs, {nearSeg s.1 s.2 b}) ∪ ⋃ A ∈ arcs, {near A.a A.ρ b} ∩ A.γ
  probes_spec := by
    rintro b R x ⟨hxb, hxT⟩
    have hbb : b ∈ ball b R := mem_ball_self (pos_of_mem_ball hxb)
    have hwalk := exists_walk (P := ball b R) hcl (f := fun t : ℝ => x + t * (b - x))
      (by fun_prop) ?_ (by simpa using hxT)
    · obtain ⟨K, hK, hKc, hxK, hend⟩ := hwalk
      simp only [Complex.ofReal_zero, zero_mul, add_zero, Complex.ofReal_one, one_mul,
        add_sub_cancel] at hxK hend
      rcases hend with h | ⟨y, hyK, hyc⟩
      · exact ⟨K, hK, hKc, hxK, b, h, Or.inr (Or.inl (Or.inl rfl))⟩
      · have hyf : y ∈ frontier carrier := mem_frontier_of_closure ((hK hyK).2) hyc
        -- continue along the boundary piece through `y`
        suffices h : ∃ K' ⊆ ball b R ∩ carrier, IsPreconnected K' ∧ y ∈ K' ∧
            (K' ∩ (marks ∪ ({b} ∪ (⋃ s ∈ segs, {nearSeg s.1 s.2 b}) ∪
              ⋃ A ∈ arcs, {near A.a A.ρ b} ∩ A.γ))).Nonempty by
          obtain ⟨K', hK', hKc', hyK', hne'⟩ := h
          exact ⟨K ∪ K', union_subset hK hK', hKc.union y hyK hyK' hKc', Or.inl hxK,
            hne'.mono (inter_subset_inter_left _ subset_union_right)⟩
        rcases hfr hyf with h | h
        · simp only [mem_iUnion, exists_prop] at h
          obtain ⟨s, hs, hys⟩ := h
          obtain ⟨K', h1, h2, h3, z, hz, hz'⟩ := reaches_segment_inter_ball y ⟨(hK hyK).1, hys⟩
          refine ⟨K', h1.trans (inter_subset_inter_right _ (hseg s hs)), h2, h3, z, hz, ?_⟩
          refine Or.inr (Or.inl (Or.inr ?_))
          simp only [mem_iUnion, exists_prop]
          exact ⟨s, hs, hz'⟩
        · simp only [mem_iUnion, exists_prop] at h
          obtain ⟨A, hA, hyA⟩ := h
          obtain ⟨hρ, hγ, hsub, hAT, hAm⟩ := harc A hA
          obtain ⟨K', h1, h2, h3, z, hz, hz'⟩ :=
            reaches_arc_inter_ball hρ.le hγ hsub y ⟨(hK hyK).1, hyA⟩
          refine ⟨K', h1.trans (inter_subset_inter_right _ hAT), h2, h3, z, hz, ?_⟩
          rcases hz' with hz' | hz'
          · exact Or.inl (hAm hz')
          · refine Or.inr (Or.inr ?_)
            simp only [mem_iUnion, exists_prop]
            exact ⟨A, hA, hz', (h1 hz).2⟩
    · rintro t ⟨ht0, ht1⟩
      have := (convex_ball b R).add_smul_sub_mem hxb hbb ⟨ht0, ht1⟩
      simpa using this

/-- A convex target needs one probe per query: any point of its intersection with the
candidate disc. Used for the Bernstein ellipse, whose boundary is neither straight nor
circular. -/
def Target.ofConvex (carrier : Set ℂ) (hcl : IsClosed carrier) (hconv : Convex ℝ carrier)
    (marks : Set ℂ) (hmarks : marks ⊆ carrier) (hne : marks.Nonempty)
    (probe : ℂ → ℝ → ℂ)
    (hprobe : ∀ b R, (ball b R ∩ carrier).Nonempty → probe b R ∈ ball b R ∩ carrier) : Target where
  carrier := carrier
  isClosed := hcl
  isPreconnected := hconv.isPreconnected
  marks := marks
  marks_sub := hmarks
  marks_nonempty := hne
  ends a ρ := sphere a ρ ∩ frontier carrier
  ends_spec := by
    rintro a ρ - x ⟨⟨hxs, hxT⟩, hxc⟩
    exact Or.inr ⟨hxs, mem_frontier_of_closure hxT hxc⟩
  probes b R := {probe b R}
  probes_spec := fun b R x hx =>
    ⟨_, subset_rfl, ((convex_ball b R).inter hconv).isPreconnected, hx, _, hprobe b R ⟨x, hx⟩,
      Or.inr rfl⟩

end PadeTaylor.Geometry

end

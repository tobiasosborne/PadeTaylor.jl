module

public import PadeTaylor.Charts.Rigidity

/-!
# Matching families and their unique gluing

`Atlas.glue` and `Atlas.restrict_glue` specify assembly and recovery of every piece.
`Atlas.extend` is the model of `glue!`. Only the pairs with the new chart carry a new condition,
which `extendChecked` reduces to germs; `disc_matching` does the same for discs. For numerical
charts `overlap_bound` gives a condition that is necessary, not sufficient.
-/

@[expose] public section

open CategoryTheory TopologicalSpace TopCat Opposite
noncomputable section

namespace PadeTaylor

variable {X : TopCat.{0}} {E : Type} {P : Rule X E} {ι : Type*}

def Matching (a : ι → Piece P) : Prop := ∀ i j, Matches (a i).sec (a j).sec

def support (a : ι → Piece P) : Opens X := ⨆ i, (a i).dom

theorem mem_support {a : ι → Piece P} {x : X} :
    x ∈ support a ↔ ∃ i, x ∈ (a i).dom := Opens.mem_iSup

theorem le_support (a : ι → Piece P) (i : ι) : (a i).dom ≤ support a :=
  le_iSup (fun i ↦ (a i).dom) i

theorem matching_iff_compatible (a : ι → Piece P) :
    Matching a ↔ (sections P).IsCompatible (fun i ↦ (a i).dom) (fun i ↦ (a i).sec) :=
  ⟨fun h i j ↦ (matches_iff _ _).mp (h i j), fun h i j ↦ (matches_iff _ _).mpr (h i j)⟩

/-- Both arbitrary indexed families and finite presentations, including the empty atlas. -/
structure Atlas (P : Rule X E) (ι : Type*) where
  pieces : ι → Piece P
  matching : Matching pieces

abbrev FiniteAtlas (P : Rule X E) (n : ℕ) := Atlas P (Fin n)

namespace Atlas

def ofCharts (a : ι → Chart P) (h : Matching fun i ↦ (a i).obj) : Atlas P ι :=
  ⟨fun i ↦ (a i).obj, h⟩

variable (A : Atlas P ι)

abbrev cover : Opens X := support A.pieces

theorem existsUnique_glue :
    ∃! s : Sec P A.cover, ∀ i, restrict (le_support A.pieces i) s = (A.pieces i).sec :=
  by
    have h := (subsheafToTypes P).existsUnique_gluing (fun i ↦ (A.pieces i).dom)
      (fun i ↦ (A.pieces i).sec) (by exact (matching_iff_compatible _).mp A.matching)
    exact h

def glue : Sec P A.cover := A.existsUnique_glue.choose

theorem restrict_glue (i : ι) :
    restrict (le_support A.pieces i) A.glue = (A.pieces i).sec :=
  A.existsUnique_glue.choose_spec.1 i

theorem glue_unique (s : Sec P A.cover)
    (h : ∀ i, restrict (le_support A.pieces i) s = (A.pieces i).sec) : s = A.glue :=
  A.existsUnique_glue.choose_spec.2 s h

theorem glue_apply (i : ι) (x : X) (hx : x ∈ (A.pieces i).dom) :
    A.glue.val ⟨x, le_support A.pieces i hx⟩ = (A.pieces i).sec.val ⟨x, hx⟩ :=
  congrFun (congrArg Subtype.val (A.restrict_glue i)) ⟨x, hx⟩

def single (a : Piece P) : Atlas P Unit := ⟨fun _ ↦ a, fun _ _ _ _ _ ↦ rfl⟩

/-- Extension keeps all original indices and allocates one fresh index. -/
def extend (b : Piece P) (h : ∀ i, Matches (A.pieces i).sec b.sec) : Atlas P (Option ι) where
  pieces := fun i ↦ Option.elim i b A.pieces
  matching := by
    rintro (_ | i) (_ | j)
    · exact fun _ _ _ ↦ rfl
    · exact (h j).symm
    · exact h i
    · exact A.matching i j

theorem extend_old (b : Piece P) (h : ∀ i, Matches (A.pieces i).sec b.sec) (i : ι) :
    (A.extend b h).pieces (some i) = A.pieces i := rfl

theorem extend_new (b : Piece P) (h : ∀ i, Matches (A.pieces i).sec b.sec) :
    (A.extend b h).pieces none = b := rfl

end Atlas

section Analytic
variable [Zero E] {Q : Rule Plane E} [HasIdentity Q]

def Atlas.extendChecked (A : Atlas Q ι) (b : Piece Q)
    (h : ∀ i, ComponentCheck (A.pieces i).sec b.sec) : Atlas Q (Option ι) :=
  A.extend b fun i ↦ matches_iff_components.mpr (h i)

/-- No condition on triple intersections. On a nonempty pairwise intersection one germ suffices. -/
theorem disc_matching {c : ι → ℂ} {r : ι → ℝ} (s : ∀ i, Sec Q (disc (c i) (r i)))
    (h : ∀ i j, (↑(disc (c i) (r i)) ∩ ↑(disc (c j) (r j)) : Set ℂ).Nonempty →
      ∃ (z : ℂ) (hi : z ∈ disc (c i) (r i)) (hj : z ∈ disc (c j) (r j)),
        germ (s i) z hi = germ (s j) z hj) :
    Matching (fun i ↦ piece (s i)) := by
  intro i j x hi hj
  obtain ⟨_, _, _, e⟩ := h i j ⟨x, hi, hj⟩
  exact disc_rigidity e x hi hj

end Analytic
/-- Exactly the presentations that admit a global reading as one section. -/
theorem matching_iff_glue (a : ι → Piece P) :
    Matching a ↔ ∃ s : Sec P (support a), ∀ i, restrict (le_support a i) s = (a i).sec := by
  refine ⟨fun h ↦ (Atlas.mk a h).existsUnique_glue.exists, ?_⟩
  rintro ⟨s, hs⟩ i j
  rw [← hs i, ← hs j]
  exact fun _ _ _ ↦ rfl

/-- Precisely the atlases whose pieces are objects of the connected chart category. -/
abbrev ChartAtlas (P : Rule X E) (ι : Type*) :=
  {A : Atlas P ι // ∀ i, connected P (A.pieces i)}

def ChartAtlas.mk (a : ι → Chart P) (h : Matching fun i ↦ (a i).obj) : ChartAtlas P ι :=
  ⟨Atlas.ofCharts a h, fun i ↦ (a i).property⟩

namespace Atlas

variable (A : Atlas P ι) (b : Piece P) (h : ∀ i, Matches (A.pieces i).sec b.sec)

theorem extend_le : A.cover ≤ (A.extend b h).cover :=
  iSup_le fun i ↦ le_support (A.extend b h).pieces (some i)

theorem extend_glue : restrict (A.extend_le b h) (A.extend b h).glue = A.glue :=
  A.glue_unique _ fun i ↦ (A.extend b h).restrict_glue (some i)

theorem extend_cover : (A.extend b h).cover = A.cover ⊔ b.dom := by
  apply le_antisymm
  · apply iSup_le
    rintro (_ | i)
    · exact le_sup_right
    · exact (le_support A.pieces i).trans le_sup_left
  · exact sup_le (A.extend_le b h) (le_support (A.extend b h).pieces none)

end Atlas
end PadeTaylor

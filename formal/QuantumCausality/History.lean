import Mathlib

namespace QuantumCausality

-- Labels 0,1 are A1,A2; labels 2,3 are B1,B2.
-- false represents A, true represents B.
def labelledHistories : Nat → List (List Nat)
  | 0 => [[]]
  | n + 1 =>
      (labelledHistories n).flatMap fun h =>
        ([0, 1, 2, 3].filter fun i => !(h.contains i)).map fun i => h ++ [i]

def typeHistories : Nat → List (List Bool)
  | 0 => [[]]
  | n + 1 =>
      (typeHistories n).flatMap fun h =>
        ([false, true].filter fun b => decide (h.count b < 2)).map fun b => h ++ [b]

def typeWord (h : List Nat) : List Bool := h.map fun i => decide (i ≥ 2)

def canonicalAux (a b : Nat) : List Bool → List Nat
  | [] => []
  | false :: h => a :: canonicalAux (a + 1) b h
  | true :: h => (2 + b) :: canonicalAux a (b + 1) h

def canonical (h : List Bool) : List Nat := canonicalAux 0 0 h

def labelledLevels : List (List (List Nat)) :=
  (List.range 5).map labelledHistories

def typeLevels : List (List (List Bool)) :=
  (List.range 5).map typeHistories

set_option maxRecDepth 4096
set_option maxHeartbeats 2000000

theorem labelled_level_counts :
    labelledLevels.map List.length = [1, 4, 12, 24, 24] := by decide

theorem type_level_counts :
    typeLevels.map List.length = [1, 2, 4, 6, 6] := by decide

theorem terminal_type_inventory :
    typeHistories 4 =
      [[false,false,true,true], [false,true,false,true],
       [false,true,true,false], [true,false,false,true],
       [true,false,true,false], [true,true,false,false]] := by decide

theorem labelled_node_count : labelledLevels.flatten.length = 65 := by decide

theorem type_node_count : typeLevels.flatten.length = 19 := by decide

theorem labelled_edge_count :
    ((List.range 4).map fun n => (labelledHistories (n + 1)).length).sum = 64 := by decide

theorem canonical_edge_count :
    ((List.range 4).map fun n => (typeHistories (n + 1)).length).sum = 18 := by decide

theorem zero_edge_count : (64 : Nat) - 18 = 46 := by decide

-- Exhaustive finite Boolean checks using kernel reduction.
theorem labelled_projection_valid :
    (List.range 5).all (fun n =>
      (labelledHistories n).all (fun h => (typeHistories n).contains (typeWord h))) = true := by
  decide

theorem canonical_lift_valid :
    (List.range 5).all (fun n =>
      (typeHistories n).all (fun h =>
        ((labelledHistories n).contains (canonical h)) &&
        (typeWord (canonical h) == h))) = true := by
  decide

end QuantumCausality

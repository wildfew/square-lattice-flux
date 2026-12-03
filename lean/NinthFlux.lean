import Std

namespace NinthFlux

set_option maxRecDepth 8192
set_option maxHeartbeats 2000000

def d : Int := 1000000
abbrev Interval := Int × Int

def add (a b : Interval) : Interval := (a.1+b.1, a.2+b.2)
def sub (a b : Interval) : Interval := (a.1-b.2, a.2-b.1)
def mul (a b : Interval) : Interval :=
  let p := a.1*b.1
  let q := a.1*b.2
  let r := a.2*b.1
  let t := a.2*b.2
  (min (min p q) (min r t) / d, -((-(max (max p q) (max r t))) / d))

def c : Interval := (3058000, 3059000)

-- Enclose each input in a width-two interval on the 10^(-6) grid.
def widen (x : Int) : Interval := (x,x+2)
def diagZero : List Int :=
  [1999999,1532088,347296,-1000001,-1879386,-1879386,-1000001,347296,1532088]
def derivZero : List Int :=
  [-1,-1113341,1705737,-1,-592397,-592397,-1,1705737,-1113341]
def diagThird : List Int :=
  [999999,-347297,-1532089,-2000001,-1532089,-347297,999999,1879385,1879385]
def derivThird : List Int :=
  [-1,-1705738,1113340,-1,1113340,-1705738,-1,592396,592396]

def path (terms : List Interval) : Interval :=
  let init : Interval × Interval := ((0,0),(d,d))
  (terms.foldl (fun p x => (p.2,sub (mul x p.2) p.1)) init).2

def numerator (diag deriv : List Int) : Interval :=
  let terms := (diag++diag).map fun x => sub c (widen x)
  (List.range 9).foldl (fun total j =>
    add total (mul (widen (deriv[j]!)) (path ((terms.drop (j+1)).take 8)))) (0,0)

def nZero := numerator diagZero derivZero
def nThird := numerator diagThird derivThird

-- N(0)-N(pi/3)=2A and N(0)+N(pi/3)=2B.
theorem opposite_harmonic_signs :
    -6240*d < (sub nZero nThird).1 ∧ (sub nZero nThird).2 < -5880*d ∧
    380*d < (add nZero nThird).1 ∧ (add nZero nThird).2 < 700*d := by decide

#print axioms opposite_harmonic_signs

end NinthFlux

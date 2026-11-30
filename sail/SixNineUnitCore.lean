import Lean

set_option linter.unusedVariables false

namespace Sail.SixNineUnitCore

/-- Original clause indices are zero-based in the regenerated 79746-clause formula. -/
theorem group977776_90 (p : Nat → Prop)
    (h1305 : p 41)
    (h1524 : p 47)
    (h1677 : p 51)
    (h2812 : p 90)
    (h3083 : p 98)
    (h3168 : p 100)
    (h4424 : p 144)
    (h4471 : p 145)
    (h5440 : p 176)
    (h8373 : p 907)
    (h8947 : p 945)
    (h79745 : p 22982)
    (h12502 : ¬ p 1177 ∨ ¬ p 144 ∨ ¬ p 145)
    (h12521 : ¬ p 1178 ∨ ¬ p 144 ∨ ¬ p 145)
    (h12862 : ¬ p 907 ∨ p 1263)
    (h12898 : ¬ p 945 ∨ p 1274)
    (h79738 : ¬ p 22982 ∨ ¬ p 306)
    (h79739 : ¬ p 22982 ∨ ¬ p 307)
    (h79741 : ¬ p 22982 ∨ p 309)
    (h79742 : ¬ p 22982 ∨ p 310)
    (h79744 : ¬ p 22982 ∨ p 312)
    (h12864 : ¬ p 923 ∨ ¬ p 1263)
    (h12899 : ¬ p 1274 ∨ p 1275)
    (h12026 : ¬ p 1144 ∨ p 306 ∨ p 307)
    (h19308 : ¬ p 2766 ∨ ¬ p 41 ∨ ¬ p 176 ∨ ¬ p 310)
    (h22433 : ¬ p 2891 ∨ ¬ p 90 ∨ ¬ p 176 ∨ ¬ p 310)
    (h28109 : ¬ p 3118 ∨ ¬ p 176 ∨ ¬ p 309 ∨ ¬ p 310)
    (h20334 : ¬ p 2807 ∨ ¬ p 41 ∨ ¬ p 310 ∨ ¬ p 312)
    (h23234 : ¬ p 2923 ∨ ¬ p 90 ∨ ¬ p 310 ∨ ¬ p 312)
    (h35085 : ¬ p 3397 ∨ ¬ p 309 ∨ ¬ p 310 ∨ ¬ p 312)
    (h12902 : ¬ p 1275 ∨ p 1276)
    (h12903 : ¬ p 970 ∨ ¬ p 1275)
    (h12874 : p 923 ∨ p 1144 ∨ p 1151)
    (h45329 : ¬ p 373 ∨ p 1177 ∨ p 1178 ∨ p 3118 ∨ p 3397)
    (h12906 : ¬ p 973 ∨ ¬ p 1276)
    (h12134 : ¬ p 1151 ∨ p 361 ∨ p 373)
    (h12922 : p 973 ∨ p 1184)
    (h1690 : ¬ p 479 ∨ ¬ p 47 ∨ ¬ p 361)
    (h1708 : ¬ p 480 ∨ ¬ p 47 ∨ ¬ p 361)
    (h12600 : ¬ p 1184 ∨ ¬ p 377)
    (h36319 : ¬ p 51 ∨ p 479 ∨ p 480 ∨ p 2766 ∨ p 2795 ∨ p 2807)
    (h12570 : ¬ p 1181 ∨ p 373 ∨ p 377)
    (h43749 : ¬ p 2795 ∨ p 5468)
    (h12916 : p 970 ∨ p 1168 ∨ p 1181)
    (h43750 : ¬ p 5468 ∨ p 5469)
    (h12376 : ¬ p 1168 ∨ p 370 ∨ p 373)
    (h43754 : ¬ p 2916 ∨ ¬ p 5469)
    (h3182 : ¬ p 571 ∨ ¬ p 98 ∨ ¬ p 370)
    (h3201 : ¬ p 572 ∨ ¬ p 98 ∨ ¬ p 370)
    (h37600 : ¬ p 100 ∨ p 571 ∨ p 572 ∨ p 2891 ∨ p 2916 ∨ p 2923)
    : False := by
  have l41 : p 41 := h1305
  have l47 : p 47 := h1524
  have l51 : p 51 := h1677
  have l90 : p 90 := h2812
  have l98 : p 98 := h3083
  have l100 : p 100 := h3168
  have l144 : p 144 := h4424
  have l145 : p 145 := h4471
  have l176 : p 176 := h5440
  have l907 : p 907 := h8373
  have l945 : p 945 := h8947
  have l22982 : p 22982 := h79745
  have l1177 : ¬ p 1177 := Or.elim h12502 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l144)) (fun tail => False.elim (tail l145)))
  have l1178 : ¬ p 1178 := Or.elim h12521 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l144)) (fun tail => False.elim (tail l145)))
  have l1263 : p 1263 := Or.elim h12862 (fun hit => False.elim (hit l907)) (fun tail => tail)
  have l1274 : p 1274 := Or.elim h12898 (fun hit => False.elim (hit l945)) (fun tail => tail)
  have l306 : ¬ p 306 := Or.elim h79738 (fun hit => False.elim (hit l22982)) (fun tail => tail)
  have l307 : ¬ p 307 := Or.elim h79739 (fun hit => False.elim (hit l22982)) (fun tail => tail)
  have l309 : p 309 := Or.elim h79741 (fun hit => False.elim (hit l22982)) (fun tail => tail)
  have l310 : p 310 := Or.elim h79742 (fun hit => False.elim (hit l22982)) (fun tail => tail)
  have l312 : p 312 := Or.elim h79744 (fun hit => False.elim (hit l22982)) (fun tail => tail)
  have l923 : ¬ p 923 := Or.elim h12864 (fun hit => hit) (fun tail => False.elim (tail l1263))
  have l1275 : p 1275 := Or.elim h12899 (fun hit => False.elim (hit l1274)) (fun tail => tail)
  have l1144 : ¬ p 1144 := Or.elim h12026 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (l306 hit)) (fun tail => False.elim (l307 tail)))
  have l2766 : ¬ p 2766 := Or.elim h19308 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l41)) (fun tail => Or.elim tail (fun hit => False.elim (hit l176)) (fun tail => False.elim (tail l310))))
  have l2891 : ¬ p 2891 := Or.elim h22433 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l90)) (fun tail => Or.elim tail (fun hit => False.elim (hit l176)) (fun tail => False.elim (tail l310))))
  have l3118 : ¬ p 3118 := Or.elim h28109 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l176)) (fun tail => Or.elim tail (fun hit => False.elim (hit l309)) (fun tail => False.elim (tail l310))))
  have l2807 : ¬ p 2807 := Or.elim h20334 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l41)) (fun tail => Or.elim tail (fun hit => False.elim (hit l310)) (fun tail => False.elim (tail l312))))
  have l2923 : ¬ p 2923 := Or.elim h23234 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l90)) (fun tail => Or.elim tail (fun hit => False.elim (hit l310)) (fun tail => False.elim (tail l312))))
  have l3397 : ¬ p 3397 := Or.elim h35085 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l309)) (fun tail => Or.elim tail (fun hit => False.elim (hit l310)) (fun tail => False.elim (tail l312))))
  have l1276 : p 1276 := Or.elim h12902 (fun hit => False.elim (hit l1275)) (fun tail => tail)
  have l970 : ¬ p 970 := Or.elim h12903 (fun hit => hit) (fun tail => False.elim (tail l1275))
  have l1151 : p 1151 := Or.elim h12874 (fun hit => False.elim (l923 hit)) (fun tail => Or.elim tail (fun hit => False.elim (l1144 hit)) (fun tail => tail))
  have l373 : ¬ p 373 := Or.elim h45329 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (l1177 hit)) (fun tail => Or.elim tail (fun hit => False.elim (l1178 hit)) (fun tail => Or.elim tail (fun hit => False.elim (l3118 hit)) (fun tail => False.elim (l3397 tail)))))
  have l973 : ¬ p 973 := Or.elim h12906 (fun hit => hit) (fun tail => False.elim (tail l1276))
  have l361 : p 361 := Or.elim h12134 (fun hit => False.elim (hit l1151)) (fun tail => Or.elim tail (fun hit => hit) (fun tail => False.elim (l373 tail)))
  have l1184 : p 1184 := Or.elim h12922 (fun hit => False.elim (l973 hit)) (fun tail => tail)
  have l479 : ¬ p 479 := Or.elim h1690 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l47)) (fun tail => False.elim (tail l361)))
  have l480 : ¬ p 480 := Or.elim h1708 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l47)) (fun tail => False.elim (tail l361)))
  have l377 : ¬ p 377 := Or.elim h12600 (fun hit => False.elim (hit l1184)) (fun tail => tail)
  have l2795 : p 2795 := Or.elim h36319 (fun hit => False.elim (hit l51)) (fun tail => Or.elim tail (fun hit => False.elim (l479 hit)) (fun tail => Or.elim tail (fun hit => False.elim (l480 hit)) (fun tail => Or.elim tail (fun hit => False.elim (l2766 hit)) (fun tail => Or.elim tail (fun hit => hit) (fun tail => False.elim (l2807 tail))))))
  have l1181 : ¬ p 1181 := Or.elim h12570 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (l373 hit)) (fun tail => False.elim (l377 tail)))
  have l5468 : p 5468 := Or.elim h43749 (fun hit => False.elim (hit l2795)) (fun tail => tail)
  have l1168 : p 1168 := Or.elim h12916 (fun hit => False.elim (l970 hit)) (fun tail => Or.elim tail (fun hit => hit) (fun tail => False.elim (l1181 tail)))
  have l5469 : p 5469 := Or.elim h43750 (fun hit => False.elim (hit l5468)) (fun tail => tail)
  have l370 : p 370 := Or.elim h12376 (fun hit => False.elim (hit l1168)) (fun tail => Or.elim tail (fun hit => hit) (fun tail => False.elim (l373 tail)))
  have l2916 : ¬ p 2916 := Or.elim h43754 (fun hit => hit) (fun tail => False.elim (tail l5469))
  have l571 : ¬ p 571 := Or.elim h3182 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l98)) (fun tail => False.elim (tail l370)))
  have l572 : ¬ p 572 := Or.elim h3201 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l98)) (fun tail => False.elim (tail l370)))
  exact Or.elim h37600 (fun hit => hit l100) (fun tail => Or.elim tail (fun hit => l571 hit) (fun tail => Or.elim tail (fun hit => l572 hit) (fun tail => Or.elim tail (fun hit => l2891 hit) (fun tail => Or.elim tail (fun hit => l2916 hit) (fun tail => l2923 tail)))))
#print axioms group977776_90

/-- Original clause indices are zero-based in the regenerated 78142-clause formula. -/
theorem group987766_52 (p : Nat → Prop)
    (h677 : p 20)
    (h802 : p 23)
    (h2471 : p 73)
    (h2520 : p 74)
    (h6819 : p 213)
    (h8202 : p 880)
    (h78141 : p 23127)
    (h12701 : ¬ p 1163 ∨ ¬ p 20 ∨ ¬ p 23)
    (h12719 : ¬ p 1164 ∨ ¬ p 20 ∨ ¬ p 23)
    (h13130 : ¬ p 1190 ∨ ¬ p 73 ∨ ¬ p 74)
    (h13148 : ¬ p 1191 ∨ ¬ p 73 ∨ ¬ p 74)
    (h13764 : ¬ p 880 ∨ p 1286)
    (h78133 : ¬ p 23127 ∨ p 305)
    (h78135 : ¬ p 23127 ∨ p 307)
    (h78136 : ¬ p 23127 ∨ p 308)
    (h13765 : ¬ p 1286 ∨ p 1287)
    (h13766 : ¬ p 894 ∨ ¬ p 1286)
    (h29363 : ¬ p 3220 ∨ ¬ p 213 ∨ ¬ p 305 ∨ ¬ p 308)
    (h29488 : ¬ p 3225 ∨ ¬ p 213 ∨ ¬ p 307 ∨ ¬ p 308)
    (h13768 : ¬ p 1287 ∨ p 1288)
    (h42426 : ¬ p 353 ∨ p 1163 ∨ p 1164 ∨ p 3220)
    (h42617 : ¬ p 364 ∨ p 1190 ∨ p 1191 ∨ p 3225)
    (h13772 : ¬ p 904 ∨ ¬ p 1288)
    (h12663 : ¬ p 1160 ∨ p 353 ∨ p 364)
    (h13788 : p 904 ∨ p 1202)
    (h13776 : p 894 ∨ p 1160 ∨ p 1168)
    (h13316 : ¬ p 1202 ∨ p 353 ∨ p 355)
    (h12784 : ¬ p 1168 ∨ ¬ p 355)
    : False := by
  have l20 : p 20 := h677
  have l23 : p 23 := h802
  have l73 : p 73 := h2471
  have l74 : p 74 := h2520
  have l213 : p 213 := h6819
  have l880 : p 880 := h8202
  have l23127 : p 23127 := h78141
  have l1163 : ¬ p 1163 := Or.elim h12701 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l20)) (fun tail => False.elim (tail l23)))
  have l1164 : ¬ p 1164 := Or.elim h12719 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l20)) (fun tail => False.elim (tail l23)))
  have l1190 : ¬ p 1190 := Or.elim h13130 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l73)) (fun tail => False.elim (tail l74)))
  have l1191 : ¬ p 1191 := Or.elim h13148 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l73)) (fun tail => False.elim (tail l74)))
  have l1286 : p 1286 := Or.elim h13764 (fun hit => False.elim (hit l880)) (fun tail => tail)
  have l305 : p 305 := Or.elim h78133 (fun hit => False.elim (hit l23127)) (fun tail => tail)
  have l307 : p 307 := Or.elim h78135 (fun hit => False.elim (hit l23127)) (fun tail => tail)
  have l308 : p 308 := Or.elim h78136 (fun hit => False.elim (hit l23127)) (fun tail => tail)
  have l1287 : p 1287 := Or.elim h13765 (fun hit => False.elim (hit l1286)) (fun tail => tail)
  have l894 : ¬ p 894 := Or.elim h13766 (fun hit => hit) (fun tail => False.elim (tail l1286))
  have l3220 : ¬ p 3220 := Or.elim h29363 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l213)) (fun tail => Or.elim tail (fun hit => False.elim (hit l305)) (fun tail => False.elim (tail l308))))
  have l3225 : ¬ p 3225 := Or.elim h29488 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (hit l213)) (fun tail => Or.elim tail (fun hit => False.elim (hit l307)) (fun tail => False.elim (tail l308))))
  have l1288 : p 1288 := Or.elim h13768 (fun hit => False.elim (hit l1287)) (fun tail => tail)
  have l353 : ¬ p 353 := Or.elim h42426 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (l1163 hit)) (fun tail => Or.elim tail (fun hit => False.elim (l1164 hit)) (fun tail => False.elim (l3220 tail))))
  have l364 : ¬ p 364 := Or.elim h42617 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (l1190 hit)) (fun tail => Or.elim tail (fun hit => False.elim (l1191 hit)) (fun tail => False.elim (l3225 tail))))
  have l904 : ¬ p 904 := Or.elim h13772 (fun hit => hit) (fun tail => False.elim (tail l1288))
  have l1160 : ¬ p 1160 := Or.elim h12663 (fun hit => hit) (fun tail => Or.elim tail (fun hit => False.elim (l353 hit)) (fun tail => False.elim (l364 tail)))
  have l1202 : p 1202 := Or.elim h13788 (fun hit => False.elim (l904 hit)) (fun tail => tail)
  have l1168 : p 1168 := Or.elim h13776 (fun hit => False.elim (l894 hit)) (fun tail => Or.elim tail (fun hit => False.elim (l1160 hit)) (fun tail => tail))
  have l355 : p 355 := Or.elim h13316 (fun hit => False.elim (hit l1202)) (fun tail => Or.elim tail (fun hit => False.elim (l353 hit)) (fun tail => tail))
  exact Or.elim h12784 (fun hit => hit l1168) (fun tail => tail l355)
#print axioms group987766_52

end Sail.SixNineUnitCore

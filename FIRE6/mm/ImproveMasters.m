(*  select integrals of level n *)
SelectNPos[list_, n_] := 
    Select[list, (Plus @@ (If[## > 0, 1, 0] & /@ (##[[2]])) == n) &];

FindBadFactorsInCoefficient[expr_] := Module[{temp}, 
    temp = First/@FactorList[expr];
    Select[temp, Or[Length[Variables[##]] > 1, And[Length[Variables[##]] == 1, Exponent[##, Variables[##][[1]]]>1]]&]
];

(*  the input format should be a list of rules, right-hand sides consisting of lists of pairs - coefficient and integral
    the format for an integral is G[pn, {indices}] 
    the coefficients should be factorized &&& *)
ImproveMasters[rules_, level_] := Module[{temp, masters, integrals, levelIntegrals, levelRules, badRules, badDenominators, badDenominatori, badLevelMastersi, badSector, alternativeMasters, alternativeMaster, i, ruleToBad, j},
    masters = Union @@ Map[First, Last /@ rules, {2}]; (* integrals appearing on the right-hand side *)
    integrals = First /@ rules; (* integrals appearing on the left-hand side *)
    levelIntegrals = SelectNPos[integrals, level]; (* integrals of this level *)
    levelRules = Select[rules, (Plus @@ (If[## > 0, 1, 0] & /@ (##[[1, 2]])) == level) &]; (* rules for integrals for this level *)
    badRules = ParallelMap[{First[##],FindBadFactorsInCoefficient[Denominator[Together[Last[##]]]]}&, Last/@levelRules, {2}]; (* replacing coeffs to lists of bad denominators *)
    badDenominators = Union[Flatten[Map[Last, badRules, {2}]]]; (* just a list of denominators *)
    If[badDenominators == {},
        Print["No bad denominators at level ", level];
        Return[];
    ];
    Print["Bad denominators at level ", level, ": ", badDenominators];
    badDenominator = Last[badDenominators];
    Print["Working with ", badDenominator];
    temp = Position[badRules, badDenominator];
    (* where at the right sides we got that denominator *);
    badLevelMasters = SelectNPos[ Union[Extract[badRules, ReplacePart[Take[##, 3], 3 -> 1] & /@ temp]], level];
    Print["Bad masters resulting in that denominator: ", badLevelMasters];
    (* take the integrals of this level that got that bad coefficient *)
    temp = Union[(If[## >= 1, 1, 0] & /@ ##[[2]]) & /@ badLevelMasters]; (* their sectors *)
    If[Length[temp] > 1, 
        Print["They are in different sectors, no way yet"];
        Return[];
    ];
    badSector = temp[[1]];
    Print["Working in sector ", badSector];

    alternativeMasters = SortBy[Complement[Select[levelIntegrals, ((If[## >= 1, 1, 0] & /@ ##[[2]]) == badSector) &], badLevelMasters], 
           {(Plus @@ (If[## >= 1, ## - 1, -##] & /@ ##[[2]])) &, Reverse[Last[##]]&}];
    (* take reduces integrals in this sector, sort them by complexity and then by bigger first indices *)

    If[alternativeMasters == {},
        Print["All reduced integrals are masters!"];
        Return[];
    ];
    For[i = 1, i <= Length[alternativeMasters], ++i,
        alternativeMaster = alternativeMasters[[i]];
        Print["Trying alternative master ", alternativeMaster];
        ruleToBad = Select[levelRules[[Position[First /@ levelRules, alternativeMaster][[1, 1]]]][[2]], MemberQ[badLevelMasters, ##[[1]]] &];
        (* rule expressing the alternative master, and we take only the coefficients by bad masters *)
        (* Print[rulesToBad];*)
        For[j = 1, j <= Length[ruleToBad], ++j,
            If[FindBadFactorsInCoefficient[Numerator[Together[Last[ruleToBad[[j]]]]]] =!= {},
                (* there is another bad coefficient in numerator *)
                Continue[];
            ];
            If[Not[MemberQ[FindBadFactorsInCoefficient[Denominator[Together[Last[ruleToBad[[j]]]]]], badDenominator]],
                (* this expression does not have the bad coefficient in the denominator, it won't help *)
                Continue[];
            ];
            Break[];
            (*found*)
        ];
        If[j > Length[ruleToBad],
            (* no way for this alternative *)
            Print["Either does not help, or introduces another bad denominator"];
            Continue[];
        ];
        Print["Suggested replacement: "];
        Print[Rule[ruleToBad[[j,1]], alternativeMaster]];
        Return[];
    ];
    Print["Non of the alternatives can help!"];
]


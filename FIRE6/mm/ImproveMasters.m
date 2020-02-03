If[Length[ReadList["!git log --oneline -1 2>/dev/null", String]] == 1,
    Print["Current commit: ", ReadList["!git log --oneline -1 2>/dev/null", String][[1]]];
]

IntegralLevel[G[_,indices_List]] := (Plus @@ (If[## > 0, 1, 0] & /@ indices))

(*  select integrals of level n *)
SelectNPos[list_, n_] :=  Select[list, (Plus @@ (If[## > 0, 1, 0] & /@ (##[[2]])) == n) &];

(* finds factors either depending on more than variable, or quadratic *)
FindBadFactorsInCoefficient[expr_] := Module[{temp, vars}, 
    temp = First/@FactorList[expr];
    temp = Select[temp, And[MemberQ[Variables[##], d], Or[Length[Variables[##]] > 1, And[Length[Variables[##]] == 1, Exponent[##, Variables[##][[1]]]>1]]]&];
    temp = If[(First[##] /. (Rule[##, 1] & /@ Variables[First[##]])) < 0, -##, ##] & /@temp; (*make free term positive *)
    temp
];

FindBadFactorsInRules[expr_] := Union[Flatten[ParallelMap[FindBadFactorsInCoefficient[Denominator[Together[Last[##]]]]&, Flatten[Last /@ expr, 1]]]]

(*  perform a replacement in the set of rules 
    replacement is a direct Mathematica rule without lists or coefficients *)
ReplaceIntegralInRules[rules_, replacement_] := Module[{temp, pos, rule, pos2, coeff},
    pos = Position[First/@rules, replacement[[2]]];
    If[pos === {},
        Print["Error in ReplaceIntegralInRules"];
        Print[replacement];
        Abort[];
    ];
    rule = rules[[pos[[1,1]]]];
    pos2 = Position[rule, replacement[[1]]][[1,2]];
    coeff = rule[[2, pos2, 2]];
    rule = Rule[replacement[[1]], Append[{##[[1]],-##[[2]]/coeff}&/@Delete[rule[[2]], pos2], {replacement[[2]], 1/coeff}]];
    (*Print[rule];*)
    (* inverting the rule according to replacement *)
    Return[Join[Map[CompoundExpression[
                    pos2 = Position[##, replacement[[1]]], 
                    If[pos2 === {},                     
                        ##, (* right hand of this rule needs no replacement *)
                        {##[[1]],
                            (* Print[pos2[[1,2]]]; *)
                            coeff = ##[[2, pos2[[1, 2]], 2]];
                            (* Print[coeff]; *)
                            temp = Join[Delete[##[[2]], pos2[[1, 2]]], {##[[1]], coeff*##[[2]]}&/@rule[[2]]]; 
                            (*substitute one rule into another, need to combine repeating terms now *)
                            temp = Reap[Sow[##[[2]], ##[[1]]] & /@ temp, _, {#1, If[Length[#2] === 1, #2[[1]], Together[Plus @@ #2]]} &][[2]];
                            (* collect coefficients with same G, take Together if there is more than one coefficient *)
                            temp = DeleteCases[temp, {_, 0}];
                            (* the coefficient could have cancelled out *)
                            temp
                        }
                    ]
          ]&,Select[Delete[rules, pos], (##[[1]] =!= replacement[[1]])&],{1}], {rule, Rule[replacement[[2]], {{replacement[[2]], 1}}]}]]
    (*  substituting into other rules 
        we remove the rule and the trivial master-rule, perform the substitution, add inverted rule and new trivial master rule*)
]


(*  the input format should be a list of rules, right-hand sides consisting of lists of pairs - coefficient and integral
    the format for an integral is G[pn, {indices}] *)
ImproveMasters[rules_, level_] := Module[{expr = rules, newPreferred, allPreferred = {}},
    While[True,
        {expr, newPreferred} = ImproveMastersStep[expr, level];
        If[newPreferred == {}, Break[]];
        Print["Step finished"];
        allPreferred = Join[allPreferred, newPreferred];
    ];
    {expr, allPreferred}
]

(* keeps only parts of relations if integrals of this level containing bad coefficients *)
(* if last parameter is True, leaves only mappings from this level to this level *)
BadRelationParts[rules_, level_, onlyCurrent_:False] := Module[{temp, levelRules, badRules},
    levelRules = Select[rules, (IntegralLevel[##[[1]]] == level) &]; (* rules for integrals for this level *)
    If[onlyCurrent,
        levelRules = Rule[First[##], Select[Last[##], (IntegralLevel[##[[1]]] == level)&]]&/@levelRules; (* and keep them to current level *)
    ];
    badRules = ParallelMap[Rule[First[##], {First[##],FindBadFactorsInCoefficient[Denominator[Together[Last[##]]]]}&/@Last[##]]&, levelRules, {1}];
    badRules = Rule[First[##], DeleteCases[Last[##], {_, {}}]] &/@ badRules;
    badRules = DeleteCases[badRules, Rule[_,{}]];
    badRules
]

(* transform a relation from a sum format to a list format *)
(* the relation should have already collected coeffs *)
RelationSum2List[relation_Rule] := Module[{temp, GGG},
    temp = Collect[Last[relation], G[__], GGG];
    temp = If[Head[temp] === Plus, List@@temp, {temp}];
    temp = List @@@ temp;
    GGG = Identity;
    Rule[First[relation],temp]
]

ImproveMastersStep[rules_, level_] := Module[{temp, masters, integrals, levelIntegrals, levelRules, badRules, badDenominators, badDenominatori, badLevelMastersi, badSector, alternativeMasters, alternativeMaster, i, ruleToBad, ji, sectorRules, newPreferred},
    masters = Union @@ Map[First, Last /@ rules, {2}]; (* integrals appearing on the right-hand side *)
    integrals = First /@ rules; (* integrals appearing on the left-hand side *)
    levelIntegrals = SelectNPos[integrals, level]; (* integrals of this level *)
    levelRules = Select[rules, (IntegralLevel[##[[1]]] == level) &]; (* rules for integrals for this level *)
    levelRules = {##[[1]], Select[##[[2]], (IntegralLevel[##[[1]]] == level)&]}&/@levelRules; (* and keep them to current level *)
    badRules = ParallelMap[{First[##],FindBadFactorsInCoefficient[Denominator[Together[Last[##]]]]}&, Last/@levelRules, {2}]; (* replacing coeffs to lists of bad denominators *)
    badDenominators = Union[Flatten[Map[Last, badRules, {2}]]]; (* just a list of denominators *)
    If[badDenominators == {},
        Print["No bad denominators at level ", level];
        Return[{rules,{}}];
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
        Return[{rules,{}}];
    ];
    badSector = temp[[1]];
    Print["Working in sector ", badSector];

    alternativeMasters = SortBy[Complement[Select[levelIntegrals, ((If[## >= 1, 1, 0] & /@ ##[[2]]) == badSector) &], badLevelMasters], 
           {IntegralLevel, Reverse[Last[##]]&}];
    (* take reduces integrals in this sector, sort them by complexity and then by bigger first indices *)

    If[alternativeMasters == {},
        Print["All reduced integrals are masters!"];
        Return[{rules,{}}];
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
                (*Print[FindBadFactorsInCoefficient[Numerator[Together[Last[ruleToBad[[j]]]]]]];*)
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
        Print["Trying master replacement: ", Rule[ruleToBad[[j,1]], alternativeMaster]];
        sectorRules = Select[levelRules, ((If[## >= 1, 1, 0] & /@ ##[[1, 2]]) == badSector) &];
        temp = ReplaceIntegralInRules[sectorRules, Rule[ruleToBad[[j,1]], alternativeMaster]];
        (* try to make this replacement *)
        temp = Union[Flatten[ParallelMap[FindBadFactorsInCoefficient[Denominator[Together[Last[##]]]] &, Last /@ temp, {2}]]];
        (* search for bad denominators again *)
        If[temp =!= {},
            Print["Bad denominators remaining in sector: ", temp];
            Continue[];
        ];
        Print["Master integrals in this sector (add to preferred):"];
        newPreferred = badLevelMasters /. Rule[ruleToBad[[j,1]], alternativeMaster];
        Print[newPreferred];
        Print["Success, replacing everywhere"];
        Return[{ReplaceIntegralInRules[rules, Rule[ruleToBad[[j,1]], alternativeMaster]],newPreferred}];
    ];
    Print["None of the alternatives can help!"];
    {rules, {}}
]


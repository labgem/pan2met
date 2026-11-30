% How to derive complex and assigned / putative derivation based on complex definitions and the sets of assigned and putative enzyme
%
% We use the following input atoms:
% - complex(Complex). Complex is a protein complex, defined as a set of protein monomer
% - complex_component(Complex, Monomer). Monomer is a component of the complex Complex
% - putative_monomer(Monomer). when the Monomer protein has putative homologous relative in the genome of the target organism
% - assigned_monomer(Monomer). when the Monomer protein is considered to certainly have an homologous relative in the genome of the target organism
%
% The output is encoded with the following atoms:
% - putative_complex(Complex). When a complex can be derived from the decision rules, but with a more dubious conclusion
% - assigned_complex(Complex). When a complex can be derived from the decision rule with a relative higher confidence
% - incomplete_complex(Complex). When a complex has at least one component with an homologous relative, but some are missing.
% - complete_complex(Complex). All components of the Complex can be produced

candidate_monomer(Monomer) :- putative_monomer(Monomer).
candidate_monomer(Monomer) :- assigned_monomer(Monomer).
% candidate monomer is the union of the sets of putative and assigned monomers


% A complex is complete if and only if all its component can be constructed from candidate monomer subparts
complete_complex(Complex) :- complex(Complex)
                           , not missing_component(Complex, _).

missing_component(Complex, Monomer) :- complex(Complex)
                              , complex_component(Complex, Monomer)
                              , not candidate_monomer(Monomer).

% We consider a complete complex to be "assigned"
assigned_complex(Complex) :- complete_complex(Complex).

% We consider a uncomplete complex, with at least two components, one being assigned to be putative
putative_complex(Complex) :- complex(Complex)
                            , not complete_complex(Complex)
                            , complex_component(Complex, Monomer1)
                            , assigned_monomer(Monomer1)
                            , complex_component(Complex, Monomer2)
                            , Monomer1 != Monomer2.

% A single monomer is not considered sufficient to consider the complexes it composes

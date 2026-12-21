# HExport(n, id, cosfile, hfile): coset labels mod G' and all automorphisms of G acting trivially on G/G'
HExport := function(n, id, cosfile, hfile)
  local G, L, D, hom, Q, QL, A, act, H, out, a;
  G := SmallGroup(n, id); L := AsSSortedList(G); D := DerivedSubgroup(G);
  hom := NaturalHomomorphismByNormalSubgroup(G, D); Q := Image(hom); QL := AsSSortedList(Q);
  out := OutputTextFile(cosfile, false); SetPrintFormattingStatus(out, false);
  AppendTo(out, JoinStringsWithSeparator(List(L, x -> String(Position(QL, Image(hom, x)) - 1)), " "), "\n");
  CloseStream(out);
  A := AutomorphismGroup(G);
  act := function(q, a) return Image(hom, Image(a, PreImagesRepresentative(hom, q))); end;
  H := Kernel(ActionHomomorphism(A, QL, act));
  out := OutputTextFile(hfile, false); SetPrintFormattingStatus(out, false);
  AppendTo(out, Size(H), "\n");
  for a in AsList(H) do
    AppendTo(out, JoinStringsWithSeparator(List(L, x -> String(Position(L, Image(a, x)) - 1)), " "), "\n");
  od;
  CloseStream(out);
  Print(n, " ", id, " |G'|=", Size(D), " Q=", StructureDescription(Q), " |Aut|=", Size(A), " |H|=", Size(H), "\n");
end;
# AExport(n, id, afile): permutations of the cosets of G' induced by all automorphisms of G (distinct ones)
AExport := function(n, id, afile)
  local G, D, hom, Q, QL, A, act, img, perms, out, p;
  G := SmallGroup(n, id); D := DerivedSubgroup(G);
  hom := NaturalHomomorphismByNormalSubgroup(G, D); Q := Image(hom); QL := AsSSortedList(Q);
  A := AutomorphismGroup(G);
  act := function(q, a) return Image(hom, Image(a, PreImagesRepresentative(hom, q))); end;
  img := Image(ActionHomomorphism(A, QL, act));
  perms := List(AsList(img), g -> List([1..Length(QL)], i -> i^g - 1));
  out := OutputTextFile(afile, false); SetPrintFormattingStatus(out, false);
  AppendTo(out, Length(perms), "\n");
  for p in perms do AppendTo(out, JoinStringsWithSeparator(List(p, String), " "), "\n"); od;
  CloseStream(out);
  Print(n, " ", id, " induced coset permutations: ", Length(perms), "\n");
end;
# HExportK(n, id, k, cosfile, hfile): like HExport but with K = a normal subgroup of order k
HExportK := function(n, id, k, cosfile, hfile)
  local G, L, K, hom, Q, QL, A, act, H, out, a;
  G := SmallGroup(n, id); L := AsSSortedList(G);
  K := First(NormalSubgroups(G), M -> Size(M) = k);
  if K = fail then Print(n, " ", id, " no normal subgroup of order ", k, "\n"); return; fi;
  hom := NaturalHomomorphismByNormalSubgroup(G, K); Q := Image(hom); QL := AsSSortedList(Q);
  out := OutputTextFile(cosfile, false); SetPrintFormattingStatus(out, false);
  AppendTo(out, JoinStringsWithSeparator(List(L, x -> String(Position(QL, Image(hom, x)) - 1)), " "), "\n");
  CloseStream(out);
  A := AutomorphismGroup(G);
  H := Filtered(AsList(A), a -> ForAll(GeneratorsOfGroup(G), g -> Image(hom, Image(a, g)) = Image(hom, g)));
  out := OutputTextFile(hfile, false); SetPrintFormattingStatus(out, false);
  AppendTo(out, Length(H), "\n");
  for a in H do AppendTo(out, JoinStringsWithSeparator(List(L, x -> String(Position(L, Image(a, x)) - 1)), " "), "\n"); od;
  CloseStream(out);
  Print(n, " ", id, " K=", StructureDescription(K), " Q=", StructureDescription(Q), " |Aut|=", Size(A), " |H|=", Length(H), "\n");
end;

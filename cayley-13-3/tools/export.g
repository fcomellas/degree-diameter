# Usage: set ORDER and IDS before reading; writes regular reps to OUTFILE
ExportGroups := function(n, ids, outfile)
  local id, G, L, N, gens, e0, g, perm, out;
  out := OutputTextFile(outfile, false);
  SetPrintFormattingStatus(out, false);
  for id in ids do
    G := SmallGroup(n, id);
    if IsAbelian(G) then continue; fi;
    L := AsSSortedList(G);
    N := Length(L);
    gens := MinimalGeneratingSet(G);
    e0 := Position(L, One(G)) - 1;
    AppendTo(out, "GROUP ", n, " ", id, " ", N, " ", Length(gens), " ", e0, "\n");
    for g in gens do
      perm := List(L, x -> Position(L, x*g) - 1);
      AppendTo(out, JoinStringsWithSeparator(List(perm, String), " "), "\n");
    od;
  od;
  CloseStream(out);
end;

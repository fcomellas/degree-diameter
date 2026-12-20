# WriteEdges(n,id,units,t,file): vertices 0..N-1 = positions in AsSSortedList(SmallGroup(n,id)) minus 1
WriteEdges := function(n, id, units, t, file)
  local G, L, S, i, x, s, j, out, cnt;
  G := SmallGroup(n, id); L := AsSSortedList(G);
  S := [];
  for i in [1..Length(units)] do x := L[units[i]+1]; Add(S, x); if i > t then Add(S, x^-1); fi; od;
  S := Set(S);
  out := OutputTextFile(file, false); SetPrintFormattingStatus(out, false);
  cnt := 0;
  for i in [1..Length(L)] do
    for s in S do
      j := Position(L, L[i]*s);
      if i < j then AppendTo(out, i-1, " ", j-1, "\n"); cnt := cnt + 1; fi;
    od;
  od;
  CloseStream(out);
  Print(file, ": ", cnt, " edges\n");
end;

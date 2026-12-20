# Verify(n,id,units,t): units are 0-based indices into AsSSortedList(SmallGroup(n,id)); first t are involutions
Verify := function(n, id, units, t)
  local G, L, S, i, x, ball, layer, new, d, sizes, s;
  G := SmallGroup(n, id);
  L := AsSSortedList(G);
  S := [];
  for i in [1..Length(units)] do
    x := L[units[i]+1];
    Add(S, x);
    if i > t then Add(S, x^-1); fi;
  od;
  S := Set(S);
  if One(G) in S then Print("identity in S!\n"); return fail; fi;
  if ForAny(S, s -> not s^-1 in S) then Print("not inverse closed\n"); return fail; fi;
  ball := [One(G)]; layer := [One(G)]; sizes := [1]; d := 0;
  while Length(ball) < Size(G) and d < 10 do
    new := Set(Concatenation(List(layer, g -> List(S, s -> g*s))));
    new := Difference(new, ball);
    ball := Union(ball, new); layer := new; d := d + 1; Add(sizes, Length(new));
  od;
  Print("SmallGroup(", n, ",", id, ") = ", StructureDescription(G), "  |S| = ", Length(S),
        "  involutions in S: ", Number(S, s -> Order(s) = 2), "  orders: ", List(S, Order), "\n");
  Print("distance distribution from identity: ", sizes, "  diameter = ", d, "  covered ", Length(ball), "/", Size(G), "\n");
  return [G, S, d];
end;

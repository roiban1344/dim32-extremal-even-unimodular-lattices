// magma file:=FILE read.m : read every row, check det G = 1 and g^T G g = G,
// print label, |Aut L|, k_max and the trace of G
after := func<s, k | s[Position(s, "\"" cat k cat "\":") + #k + 3 .. #s]>;
integer := func<s, k | StringToInteger(t[1 .. Position(t, ",") - 1]) where t is after(s, k)>;
integers := func<s, k | eval t[1 .. Position(t, "]")] where t is after(s, k)>;
label := func<s | t[2 .. Position(t, ",") - 2] where t is after(s, "label")>;
gram := func<s | SymmetricMatrix(Integers(), integers(s, "gram_lower"))>;
generators := func<s | Position(s, "\"generators\":") eq 0 select [] else
  [Matrix(Integers(), g) : g in eval t[1 .. Position(t, "]]]") + 2]] where t is after(s, "generators")>;

F := Open(file, "r");
while true do
  s := Gets(F);
  if IsEof(s) then break; end if;
  G := gram(s);
  assert Determinant(G) eq 1 and IsPositiveDefinite(G);
  assert forall{g : g in generators(s) | Transpose(g) * G * g eq G};
  printf "%o %o %o %o\n", label(s), integer(s, "aut_order"), integer(s, "k_max"), Trace(G);
end while;
quit;

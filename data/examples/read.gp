\\ FILE=... gp -q read.gp: read every row, check det G = 1, no vector of norm 2 and g^T G g = G,
\\ print label, |Aut L|, k_max and the trace of G
\\ row(s): a line of the file as a Map; {"key":value,...} is rewritten as ["key",value,...]
row(s) = my(v = eval(Str("[", strjoin(strsplit(strsplit(strsplit(s, "{")[2], "}")[1], "\":"), "\","), "]"))); Map(matrix(#v\2, 2, i, j, v[2*i-2+j]));
gram(r) = my(g = mapget(r, "gram_lower")); matrix(32, 32, i, j, my(m = max(i, j)); g[m*(m-1)/2 + min(i, j)]);
generators(r) = if(mapisdefined(r, "generators"), [matrix(32, 32, i, j, g[i][j]) | g <- mapget(r, "generators")], []);
{
  foreach(readstr(getenv("FILE")), s,
    r = row(s); G = gram(r);
    if(matdet(G) != 1 || qfminim(G, 2, 0)[1] != 0, error("Gram matrix"));
    foreach(generators(r), g, if(g~ * G * g != G, error("generator")));
    print(mapget(r, "label"), " ", mapget(r, "aut_order"), " ", mapget(r, "k_max"), " ", trace(G)));
}
quit

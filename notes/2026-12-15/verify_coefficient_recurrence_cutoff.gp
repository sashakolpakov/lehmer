\\ Exact checks for the coefficient recurrence and the three sharp seed families.

recurrence_order(P) = {
  my(d = poldegree(P));
  for (s = 1, ceil(d/2),
    for (e = 0, s,
      my(rows = max(0, d+e-2*s-1));
      if (!rows, return(s));
      my(T = matrix(rows, e+1, i, j, polcoef(P, s+i-j+1)));
      my(K = matker(T), dim = matsize(K)[2]);
      if (dim && K[1,] != vector(dim) && K[e+1,] != vector(dim), return(s));
    );
  );
  error("no recurrence order found");
}

verify() = {
  if ((13/10)*(31/32)*(1-1/50-1/1022) <= 61/50, error("cutoff margin"));
  if (1023/101-5 <= 5 || 1+5+5^2/2+5^3/6 <= 32, error("circle error"));
  if ((13/10)^26 <= 18*35, error("order-two radius comparison"));
  my(seeds = [x-2, x^2-x-1, x^3-x-1], denominators = [x+1, 1, x+1]);
  for (i = 1, #seeds,
    my(B = seeds[i], F = x^360*B+polrecip(B));
    my(P = F / denominators[i]);
    if (type(P) != "t_POL" || !polisirreducible(P) || polrecip(P)!=P,
       error("factor check for seed ", B));
    if (recurrence_order(P) != i, error("recurrence order for seed ", B));
  );
  forprime (q = 7, 47,
    my(Q = 1-x^(q-1)-x^q-x^(q+1)+x^(2*q));
    if (recurrence_order(Q) != q-1, error("middle block at prime ", q));
  );
  my(L = x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1);
  if (recurrence_order(L) != 3, error("Lehmer polynomial recurrence order"));
  print("Cutoff constants, three degree-360-shift factors, and prime masks through 47 passed.");
}
verify()

\\ Run with gp -q -f verify_pisot_shift_degree_multiplicities.gp.

verify_multiplicities() = {
  my(seed = x^3-x-1, reversal = 1-x^2-x^3);
  my(orders = [], divisors_by_sign = [List(), List()]);
  my(period = 360, counts = vector(180), histogram, ratios, half_period);
  if (gcd(seed, reversal) != 1, error("seed and reversal must be coprime"));

  for (order = 1, 288,
    if (eulerphi(order) > 12, next);
    my(phi = polcyclo(order), z = Mod(x, phi));
    my(f = Mod(reversal, phi) / Mod(seed, phi));
    my(derivative_index = lift(z * (Mod(deriv(reversal), phi) / Mod(reversal, phi)
                         - Mod(deriv(seed), phi) / Mod(seed, phi))));
    for (sign_index = 1, 2,
      my(sign = 2*sign_index-3, power = z^0);
      for (residue = 0, order-1,
        if (power == -sign*f,
          orders = setunion(orders, [order]);
          listput(divisors_by_sign[sign_index], [order, residue]);
          if (poldegree(derivative_index) <= 0,
            my(candidate = polcoef(derivative_index, 0));
            if (denominator(candidate) == 1 && candidate >= 97 && candidate % order == residue,
              error("multiple cyclotomic root at shift ", candidate));
          );
        );
        power *= z;
      );
    );
  );
  if (orders != [1,2,3,5,8,12,18,30], error("unexpected orders ", orders));
  if (lcm(orders) != period, error("host period"));

  for (shift = 0, period-1,
    for (sign_index = 1, 2,
      my(removed_degree = 0);
      for (j = 1, #divisors_by_sign[sign_index],
        my(rule = divisors_by_sign[sign_index][j]);
        if (shift % rule[1] == rule[2], removed_degree += eulerphi(rule[1]));
      );
      my(degree = shift+3-removed_degree);
      if (degree % 2, error("unexpected parity at shift ", shift));
      counts[1 + (degree/2) % (period/2)]++;
    );
  );
  histogram = vector(8, value, sum(j=1, #counts, counts[j] == value));
  if (histogram != [7,23,36,47,43,15,6,3] || vecsum(counts) != 720,
    error("degree multiplicities ", histogram));
  half_period = select(t -> counts == vector(#counts, j, counts[1+(j-1+t)%#counts]), divisors(#counts));
  if (half_period != [180], error("minimal index period"));
  ratios = vector(period, j, counts[1+(j-1)%#counts]
                            / (counts[1+((j-1)\2)%#counts] * counts[1+(j\2)%#counts]));
  if (vecmin(ratios) != 1/25 || vecmax(ratios) != 5, error("half-degree extrema"));
  print("Cyclotomic orders ", orders, "; index period ", #counts, "; mean multiplicity 4.");
  print("Histogram for multiplicities 1 through 8: ", histogram);
  print("Smallest and largest multiplicity ratios: ", vecmin(ratios), ", ", vecmax(ratios));
};

iferr(verify_multiplicities(), err, print(err); quit(1));

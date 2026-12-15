\\ Verify the finite catalogue in the three-run degree-cutoff proof.
\\ Run with gp -fq verify_reciprocal_quadrinomial_minimum.gp.

compare_measure(polynomial, threshold) = {
  my(degree = poldegree(polynomial), graeffe = polynomial, power = 1);
  my(num = numerator(threshold), den = denominator(threshold));
  for(step = 0, 12,
    my(coefficients = apply(abs, Vec(graeffe)));
    if(den^power * vecmax(coefficients) > 2^degree * num^power,
      return([1, step]));
    if(den^power * vecsum(coefficients) < num^power,
      return([-1, step]));
    graeffe = polgraeffe(graeffe);
    power *= 2;
  );
  error("Undecided comparison", [polynomial, threshold]);
};

{
  my(checked = 0, maximum_steps = 0, below = List());
  my(expected = [[2,1,-1,-3], [2,1,-1,-2], [2,1,1,2], [2,1,1,3],
                 [3,1,-1,-2], [3,1,-1,2], [5,2,-1,-2], [5,2,1,-2]]);
  my(cyclotomics = [(1-x)^3, (1-x)*(x^2-x+1), (1+x)*(x^2+x+1),
                    (1+x)^3, (1-x)^3*(1+x), (1-x)*(1+x)^3]);
  my(minimizer = x^7-2*x^5-2*x^2+1);
  my(quartets = concat(cyclotomics, [subst(minimizer, x, -x), minimizer]));
  for(m = 2, 55,
    for(r = 1, m-1,
      if(gcd(m, r) != 1, next);
      forstep(sign = -1, 1, 2,
        for(a = -4, 4,
          if(abs(a) < 2, next);
          my(polynomial = 1+a*x^r+sign*a*x^m+sign*x^(m+r));
          my(result = compare_measure(polynomial, 25/16));
          checked++;
          maximum_steps = max(maximum_steps, result[2]);
          if(result[1] < 0,
            listput(below, [m, r, sign, a]);
            if(polynomial != quartets[#below], error("Factor mismatch", polynomial));
          );
        );
      );
    );
  );
  if(Vec(below) != expected || checked != 11268 || maximum_steps != 9,
    error("Catalogue mismatch", [Vec(below), checked, maximum_steps]));
  if(compare_measure(minimizer, 3/2)[1] != 1, error("Lower endpoint"));
  if(!polisirreducible(subst(minimizer, x, -x)/(1-x)), error("Three-run factor"));
  print(checked, " comparisons, ", #below, " below 25/16, ", maximum_steps,
        " Graeffe steps at most. Six cyclotomic products and two minimizers.");
}

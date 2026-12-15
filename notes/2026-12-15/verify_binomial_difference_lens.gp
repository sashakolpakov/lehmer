\\ Bound the modulus of a cyclotomic product on the boundary of two disks.
\\ Run: gp -q notes/2026-12-15/verify_binomial_difference_lens.gp

base = (x-1)^2 * polcyclo(3) * polcyclo(4) * polcyclo(6) * polcyclo(10);
coefficients = Vecrev(base);

\\ u = z*conj(z), v = z+conj(z). The trace vector gives z^k+conj(z)^k.
squared_modulus(u, v, power) = {
  my(d = poldegree(base), traces = vector(d+1), value = 0);
  traces[1] = 2;
  traces[2] = v;
  for(k = 2, d, traces[k+1] = v*traces[k] - u*traces[k-1]);
  for(j = 0, d,
    value += coefficients[j+1]^2 * u^j;
    for(i = j+1, d,
      value += coefficients[i+1]*coefficients[j+1] * u^j * traces[i-j+1]
    )
  );
  return(u^power * value);
}

\\ On the unit interval Bernstein basis functions are nonnegative and sum to one.
bernstein_upper(f, lower, upper) = {
  my(d = poldegree(f), shifted = subst(f, x, lower+(upper-lower)*x));
  return(vecmax(vector(d+1, j,
    sum(k = 0, j-1, polcoef(shifted,k) * binomial(j-1,k)/binomial(d,k))
  )));
}

four_intervals(f, lower, upper) = {
  my(h = (upper-lower)/4);
  return(vecmax(vector(4, j, bernstein_upper(f, lower+(j-1)*h, lower+j*h))));
}

boundary_enclosures(radius, K, power) = {
  my(offset = 1-K^2, u_max = radius^2, outer, inner);
  outer = four_intervals(squared_modulus(x, x+offset, power), (K-1)^2, u_max);
  inner = four_intervals(squared_modulus(u_max, x, power), u_max+offset, 2*radius);
  return([ceil(1000*outer), ceil(1000*inner)]);
}

bounds = boundary_enclosures(101/100, 7/4, 21);
if(bounds != [818,866] || 866/1000 >= (15/16)^2, error("first lens"));
print("Squared-modulus upper bounds at 7/4: ", bounds, " / 1000.");
bounds = boundary_enclosures(101/100, 351/200, 23);
if(bounds != [926,908], error("second lens"));
if((1+(7/4)^2-(101/100)^2)^2 <= 3*(7/4)^2, error("angular bound"));
if(1+53/40+40/53 >= (351/200)^2, error("cubic root bound"));
print("Squared-modulus upper bounds at 351/200: ", bounds, " / 1000.");

# A degree cutoff from the discriminant of the thirty-first powers

One Laurent coefficient gives an effective degree cutoff for a class of reciprocal polynomials of arbitrary signature. At measure threshold $6/5$ its exact degree polynomial, counting individual admissible inputs, is $2z^{10}$. The two inputs are Lehmer's polynomial and its reflection. Among the tests at multiples $jd^2$ of the squared degree, they first pass at $j=2$.

Use monic irreducible reciprocal integer polynomials $P$ of even degree $d\ge8$, with nontorsion roots and no root-of-unity quotient between distinct roots. Let $P^{[s]}$ be the monic polynomial with roots $\alpha_i^s$, where the $\alpha_i$ are the roots of $P$. Its degree is $d$ and its discriminant is nonzero by the quotient condition. Write $v_2$ for the exponent of two in a nonzero integer. The class for this calculation is given by the single test

```math
            v_2\bigl(\mathop{\mathrm{disc}}(P^{[31]})\bigr)
                         \ge \tfrac12d(d-1).                            \tag{1}
```

For a polynomial $B$ let $\Delta_k(B)$ be the Gram determinant of its first $k$ coefficient shifts, with $\Delta_0=1$, and put $G_B(z)=\sum_{k\ge0}\Delta_k(B)z^k$. For $B=P^{[31]}$, the leading Laurent coefficient at one of the rational continuation recovers the integer in (1):

```math
      \left|\lim_{z\to1}(1-z)^{d+1}G_B(z)\right|
                       =\frac{d!}{|\mathop{\mathrm{disc}}B|}.
```

Equivalently compute $`B(X)=\mathop{\mathrm{Res}}_Y(P(Y),X-Y^{31})`$ directly. A sufficient local condition for (1) is that at least half of the $d(d-1)$ ordered ratios of distinct roots lie in the unramified quintic extension of $\mathbb Q_2$, in one fixed embedding of the splitting field. Those ratios are units, and the residue field has multiplicative order $31$. Each corresponding difference $\alpha_i^{31}-\alpha_j^{31}$ therefore has valuation at least one, normalized by $v_2(2)=1$. All remaining differences have nonnegative valuation. The product over ordered pairs is the discriminant up to sign. [Laurent coefficient and proof](what-the-pole-at-one-and-the-ratio-poles-of-a-gram-series-determine.md#two-pole-orders-with-exact-coefficients)

## The uniform tail bound

Write $H=\log M(P)$. Mahler's discriminant inequality and $M(P^{[31]})=M(P)^{31}$ give

```math
   \tfrac12 d(d-1)\log2\ \le\ \log|\mathop{\mathrm{disc}}(P^{[31]})|
                       \ \le\ d\log d+62(d-1)H .                      \tag{2}
```

If $M(P)\le6/5$, (2) is impossible in every degree $d\ge44$. Dividing (2) by $d-1$ would require $d\log2/2\le d\log d/(d-1)+62\log(6/5)$. At $44$ the reverse strict inequality is the integer test $2^{946}5^{2666}>44^{44}6^{2666}$. The derivative of $d\log d/(d-1)$ is $(d-1-\log d)/(d-1)^2\le1/(d-1)<\log2/2$ for $d\ge44$. Thus it suffices to examine the even degrees through $42$. The variational Gram inequality $R_k(P)=\Delta_k(P)/\Delta_{k-1}(P)\ge M(P)^2$ gives the same degree bound for $R_k(P)\le36/25$ at every $k$. [Mahler's discriminant inequality](https://ems.press/books/dms/252/4993) · [Gram inequality](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

## The remaining two signs

The complete small-measure census through degree $44$ leaves two polynomials $L,S$ and their reflections at threshold $6/5$, with degrees ten and eighteen. The code below specifies both. Modulo two, $L$ has two distinct irreducible quintic factors, so all ten roots are units of the unramified quintic extension by Hensel's lemma. For $S$ the two factors have degree nine. Its roots reduce to distinct elements of $\mathbb F_{2^9}^\times$, where raising to the thirty-first power is bijective since $\gcd(31,511)=1$. Thus $L$ satisfies (1) and $S$ fails it. The exact valuations are $100$ and $0$. Reflection preserves both the absolute discriminant and the Gram ratios. [Mossinghoff, Rhin and Wu, exhaustive census](https://doi.org/10.1080/10586458.2008.10128872) · [Threshold and normalization checks](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

For the degree-indexed generating function that records the Gram comparisons, let $b_{d,j}$ indicate the presence in this class of an input with $R_{jd^2}(P)<36/25$. The ratios decrease with $k$. For $L$, the comparison fails at $j=1$ and passes at $j=2$. Hence the degree polynomial for the single test $R_{d^2}\le36/25$ is zero, while the series retaining all tests, counting the degree once, is

```math
  \sum_{d,j\ge1} b_{d,j}\binom j2 z^{dj}
         =\sum_{j\ge2}\binom j2 z^{10j}
         =\frac{z^{20}}{(1-z^{10})^3}.
```

The unrestricted degree series would also have to count inputs outside (1). [Definition of the full series](counting-exceptional-degrees-at-roots-of-unity.md#a-series-built-from-integer-determinants)

Here is an exact PARI/GP check. The complementary minor in the companion matrix computes the Gram determinant for these reciprocal inputs. [Companion formula](what-is-finite-in-the-determinant-gap.md#an-exact-generating-function-at-fixed-degree)

```gp
minor(P,k) = {
  my(d=poldegree(P), C=matcompanion(P^2)^k);
  matdet(matrix(d,d,i,j,C[d+i,d+j]));
};
threshold(P,j) = {
  my(k=j*poldegree(P)^2);
  sign(25*minor(P,k)-36*minor(P,k-1));
};
{
L=y^10+y^9-y^7-y^6-y^5-y^4-y^3+y+1;
v=[1,1,1,1,0,0,-1,-1,-1,-1];
S=sum(i=0,8,v[i+1]*(y^i+y^(18-i)))+v[10]*y^9;
if(2^(44*43/2)*5^(62*43)<=44^44*6^(62*43),error("cutoff"));
if(factormod(L,2,1)!=[5,1;5,1] || factormod(S,2,1)!=[9,1;9,1],error("factor degrees"));
vals=vector(2,i,valuation(poldisc(polresultant([L,S][i],x-y^31,y)),2));
if(vals!=[100,0],error("discriminants"));
if(vector(2,j,threshold(L,j))!=[1,-1] || vector(3,j,threshold(S,j))!=[1,1,-1],error("Gram ratios"));
print("Valuations ",vals,"; first passing Gram indices 2 and 3.");
}
```

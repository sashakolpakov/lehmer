# The first switch in the degree-weighted Gram determinant

Let $P$ range over the original monic, irreducible, noncyclotomic reciprocal integer polynomials of even degree $d\ge8$, with coefficient magnitudes at most $2^{d+1}$ and no root-of-unity quotient of distinct roots. Let $\Delta_k$ be the Gram determinant of the coefficient vectors of $P,XP,\ldots,X^{k-1}P$, and write $R(P)=\Delta_{d^2}/\Delta_{d^2-1}$. For every real $\eta\ge5/4$, the exact minimum is

~~~math
 c_\eta=\min_P d^\eta\ln R(P)=\min\{8^\eta\ln A,\;10^\eta\ln B\},
 \qquad
 A=\frac{6699930380939695}{3764070142747764},\quad
 B=\frac{29968795561458211947615}{20148679502331732000352}.
~~~

In particular, $c_2=64\ln A=36.90216183855635\ldots$. Up to $X\mapsto-X$ its only minimizer is $P_8=X^8-X^5-X^4-X^3+1$. As $\eta$ descends, the first change in minimizing degree occurs at

~~~math
 \eta_*=\frac{\ln(\ln A/\ln B)}{\ln(10/8)}=1.67229060303874\ldots .
~~~

Above this value only $P_8$ and its reflection minimize. Below it, down to $5/4$ inclusive, only $P_{10}=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$ and its reflection minimize. Both pairs minimize at equality. These results specify the first two minimizing degrees in the integral criterion for a uniform margin. The behavior as $\eta$ decreases to zero remains open. [The degree integral and the endpoint](a-finite-degree-cutoff-at-every-sublinear-power-of-the-coefficient-index.md#the-endpoint-and-the-original-gram-ratios)

## The two small-degree computations

The Gram bound $R(P)\ge M(P)^2$ means any polynomial improving or tying a trial at the same degree must have $M(P)\le\sqrt{R(\text{trial})}$. At degree eight, $\sqrt A<1.335$. Boyd's exhaustive Table 1 gives only $P_8$ up to reflection in this range, with the next entry above $1.359$. At degree ten, $\sqrt B<1.220$. Exactly two polynomials qualify up to reflection, namely $P_{10}$ and $Q_{10}=X^{10}-X^6-X^5-X^4+1$. Their measures are respectively $1.1762808\ldots$ and $1.2163916\ldots$, and the third entry exceeds $1.230$. The table also gives irreducibility and a unique exterior root for the two winners. The latter property rules out any torsion quotient, since a Galois automorphism taking one of a proposed distinct pair to the exterior root would take both to roots of that same modulus. Both winners meet the coefficient bound. [Boyd, Table 1, pp. 1373–1374](https://doi.org/10.1090/S0025-5718-1980-0583514-9) · [Gram inequality](what-is-finite-in-the-determinant-gap.md)

The ratios at $P_8$ and $P_{10}$ are $A$ and $B$. At $Q_{10}$ the exact ratio is $4295416174858593882605385/2694838366466057274805114>B$. Replacing $X$ by $-X$ preserves every Gram determinant because it conjugates the Gram matrix by a diagonal sign matrix. This PARI/GP certificate evaluates all three by integer autocorrelations.

~~~gp
gram_ratio(P) = {
  my(c = Vec(P), d = poldegree(P), k = d^2);
  my(a = vector(d+1, j, sum(i=1, d+2-j, c[i]*c[i+j-1])));
  my(D = matrix(k,k,i,j,if(abs(i-j)>d,0,a[abs(i-j)+1])));
  matdet(D)/matdet(D[1..k-1,1..k-1])
};
octic = x^8-x^5-x^4-x^3+1;
lehmer = x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
decic = x^10-x^6-x^5-x^4+1;
actual = apply(gram_ratio, [octic,lehmer,decic]);
expected = [6699930380939695/3764070142747764,29968795561458211947615/20148679502331732000352,4295416174858593882605385/2694838366466057274805114];
if(actual != expected || actual[3] <= actual[2], error("Gram comparison"));
~~~

## Excluding all larger degrees

It suffices to beat the degree-ten trial at $\eta=5/4$. For every $d>10$ the relative weight $(d/10)^\eta$ increases with $\eta$. In the following bounds we use $\ln B<0.398$.

* At $d=12$, the degree minimum gives $M>1.22$. Thus $(12/10)^{5/4}\ln R>2(12/10)^{5/4}\ln(1.22)>0.499$.
* For $14\le d\le54$, use $M>7/6$ to obtain $(d/10)^{5/4}\ln R>2(14/10)^{5/4}\ln(7/6)>0.469$. These degree minima apply because a polynomial of the form $S(X^m)$ for $m>1$ would have a root-of-unity quotient between distinct roots. [Mossinghoff, Rhin and Wu, Theorem 1 and Table 1](https://doi.org/10.1080/10586458.2008.10128872)
* For $56\le d\le190$, Voutier gives $\ln R>1.12(\ln\ln d/\ln d)^3$. After multiplying by $(d/10)^{5/4}$ the bound increases, since its logarithmic derivative with respect to $\ln d$ is $5/4-3/\ln d+3/(\ln d\ln\ln d)>0$. Its value at 56 exceeds $0.3995$. [Voutier, strengthened coefficient for degrees 22 through 190](https://arxiv.org/pdf/1211.3110#page=12)
* For even $d\ge192$, use $\ln R>4/(\ln(3d))^3$. The weighted bound increases since $5/4>3/\ln(3d)$ and its value at 192 exceeds $0.626$. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

The following Python-FLINT interval checks certify the rounded cutoffs used above. For the two surviving degrees, equality of the costs has the unique solution $`\eta_*`$ displayed above, since $A>B>1$ and $10/8>1$.

~~~python
from flint import arb, ctx

ctx.prec = 160
a = arb(6699930380939695) / 3764070142747764
b = arb(29968795561458211947615) / 20148679502331732000352
assert a.sqrt() < arb("1.335") and b.sqrt() < arb("1.220")
assert b.log() < arb("0.398")

def weight(d):
    return (arb(d) / 10) ** (arb(5) / 4)

assert 2 * weight(12) * arb("1.22").log() > arb("0.499")
assert 2 * weight(14) * (arb(7) / 6).log() > arb("0.469")
t = arb(56).log()
assert weight(56) * arb("1.12") * (t.log() / t) ** 3 > arb("0.3995")
assert weight(192) * 4 / arb(576).log() ** 3 > arb("0.626")
switch = (a.log() / b.log()).log() / (arb(10) / 8).log()
assert arb("1.67229060303874") < switch < arb("1.67229060303875")
~~~

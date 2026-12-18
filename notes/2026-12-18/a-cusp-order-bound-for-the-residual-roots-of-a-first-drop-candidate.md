# A cusp order bound for the residual roots of a first-drop candidate

For a monic irreducible unit polynomial $P$ of degree $d\ge2$, let $m_r$ count with multiplicity the roots of order $r$ of its reduction over the algebraic closure of $\mathbb F_2$. All orders are odd. Assume the quotient of any two distinct complex roots of $P$ is nontorsion, as holds for every unrestricted score winner. Write $M(P)$ for its Mahler measure. The modular form

~~~math
 A_P(z)=\prod_{r:m_r>0}\Delta(rz)^{m_r}
~~~

has weight $12d$ on $\Gamma_0(N)$, with $N$ the least common multiple of the occupied orders. Here $\Delta$ is the classical modular discriminant. The multiplicities retain how much of the degree occurs at each order. The parity product for a single polynomial only records whether some order divides the index. For the degree-ten benchmark all ten residual roots have order 31. [Parity product](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial) · [Power stability of winners](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree)

For a positive integer $c$, define its normalized cusp order by

~~~math
 S_P(c)=-\lim_{y\downarrow0}\frac{cy}{2\pi d}\ln|A_P(1/c+iy)|
       =\frac1d\sum_r m_r\frac{\gcd(c,r)^2}{cr}.
~~~

In particular $S_{P_0}(31)=1$ for the benchmark $P_0$. To prove the formula, $r/c$ has reduced denominator $c/\gcd(c,r)$. Modular inversion there sends the height $ry$ to $1/((c/\gcd(c,r))^2ry)$. The simple zero of $\Delta$ at infinity gives the displayed limit, since the weight factor contributes only $O_{c,r}(|\ln y|)$. [Discriminant and eta transformation](https://dlmf.nist.gov/23.18)

## What a large cusp order forces

Let $u=\sqrt{c(1+\log_2 d)/d}$ and $\kappa=3/(2\sqrt2)$. For $u\le1$ the following bound is uniform in $c$, $N$ and the polynomial,

~~~math
 S_P(c)\le 2(1-1/d)\log_2 M(P)
             +\kappa u\bigl(1+\ln(1/u)\bigr).
~~~

In particular any sequence of putative benchmark beaters with $d\to\infty$ and $c=o(d/\ln d)$ has upper limit of $S_P(c)$ at most $2\log_2 M(P_0)$, which is less than $0.47$. Even the choice of $c$ may depend on $P$. Conversely a fixed positive lower bound on $S_P(c)$ in this range gives a uniform positive lower bound on $\ln M(P)$ for that class at sufficiently large degree. To deduce the unrestricted gap this way one would need such a cusp for every sufficiently small-measure candidate. Its existence remains open.

For the proof, suppose $L$ distinct residual values carry $R$ roots counted with multiplicity. For a power of two $n$, let $D_n$ denote the discriminant of the polynomial whose roots are the $`n`$th powers of the roots of $P$. It is a nonzero integer by the hypothesis on root quotients. Hadamard's determinant bound and the binary valuation estimate give

~~~math
 \log_2|D_n|\le d\log_2d+2n(d-1)\log_2 M(P),\qquad
 v_2(D_n)/n\ge(1-1/n)R-nL/4 .
~~~

For the second estimate, lift a residual root of multiplicity $s$ to its odd-order root of unity in an unramified extension at two. Hensel factorization gives a degree-$`s`$ factor which, after translation by that lift, reduces to $X^s$. Its roots have valuation at least $1/s$, with $v_2(2)=1$, by the ultrametric inequality applied to the monic equation. Hence any two roots lifting the same residue have difference of valuation at least $1/s$. Squaring units raises the valuation of their difference from $v$ to at least $\min(2v,1+v)$. After powering by $n$, the original cluster contributes at least $s(s-1)\min(1/s,1/n)$ to $v_2(D_n)/n$. This is at least $(1-1/n)s-n/4$, using $s(1-s/n)\le n/4$ when $s\le n$. Summing gives the claimed bound. [Powered discriminant argument](../2026-12-17/three-powered-widths-and-the-level-31-discriminant.md#a-degree-cutoff-for-competitors-sharing-the-order-31-roots)

Since $R\le d$ and $v_2(D_n)\le\log_2|D_n|$, these inequalities imply

~~~math
 \frac Rd\le 2(1-1/d)\log_2 M(P)
           +\frac{1+\log_2 d}{n}+\frac{nL}{4d}.
~~~

For $L>0$ take the nearest power of two on the logarithmic scale to $2\sqrt{d(1+\log_2d)/L}$. This is an allowed positive integer because $L\le d$. Rounding costs a factor at most $\kappa$ over the continuous minimum of the last two terms. Thus the excess above the measure term is at most $\kappa\sqrt{L(1+\log_2d)/d}$.

For $0<t\le1$, collect the residual values for which $\gcd(c,r)^2/(cr)\ge t$. For each such order, $k=r/\gcd(c,r)\le1/t$, and $r$ divides $ck$. All the collected values are roots of some $X^{ck}-1$ for $1\le k\le1/t$. Their number $L$ is at most $c\sum_{k\le1/t}k\le c/t^2$. The fraction of the degree at those values therefore exceeds the measure term by at most $\min(1,\kappa u/t)$, including when the collection is empty. Integrating for $0<t\le1$ gives the cusp order. Splitting the integral at $t=u$ gives the stated error.

## Why keeping the multiplicities matters

The unweighted parity product can agree exactly with the benchmark in unbounded degree and unbounded measure, even among Salem polynomials. Write $P_0(X)=X^5 Q_0(X+X^{-1})$ with $Q_0$ monic irreducible of degree five. For any positive integer $s$ put $r=5s$ and let $R(T)=U_{r-1}(T/2)$, monic with simple roots $2\cos(k\pi/r)$ for $1\le k<r$. For a positive even integer $B$ set

~~~math
 Q_B(T)=Q_0(T)^s-BR(T),\qquad P_B(X)=X^r Q_B(X+X^{-1}).
~~~

For each fixed $s$ and sufficiently large $B$, $Q_B$ has one real root near each simple zero of $R$, by sign changes, and one real root $B+O_s(1)$ by the sum of the roots. The polynomials $Q_0$ and $R$ are coprime since $Q_0$ is irreducible and has a root above two. A proper factorization of $Q_B$ would have a monic integral nonconstant factor all of whose roots were in $(-2,2)$. For fixed $s$ there are finitely many such factors by the elementary coefficient bounds. One occurring for two different $B$ would divide both $R$ and $Q_0^s$. Thus $Q_B$ is irreducible for all sufficiently large $B$.

If $a$ is the root above two, $a^2-4$ is negative at another real embedding of $\mathbb Q(a)$ and hence is not a square in that field. It follows that $P_B$ is irreducible of degree $2r$. It has a real reciprocal pair off the unit circle and all other roots on it, so its larger real root is a Salem number tending to infinity with $B$. No quotient of two distinct roots is torsion, since an embedding taking the first root to that unique root of largest modulus would preserve equality of moduli for a torsion quotient. Modulo two, $P_B$ equals $P_0^s$, so every such polynomial has exactly the benchmark's individual parity product $\Delta(z)/\Delta(31z)$. Their normalized cusp order $S_{P_B}(31)$ is also one. The inequality above explains why this cusp behavior is incompatible with uniformly small measure at sufficiently large degree. These examples alone give no evidence of a competitor below the benchmark.

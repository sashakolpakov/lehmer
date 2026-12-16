# A uniform semiprime test for modularity of the first-drop series

There is a level-independent meaning of “close to modular” that would rule out a first drop. Compare coefficient parities only at products of two distinct primes in the same interval. After a drop every holomorphic modular form on $\Gamma_0(N)$ of integral weight at least two with trivial nebentypus and integral Fourier coefficients misses at least one quarter of these parities in the limit. At the benchmark a fixed weight-twelve cusp form matches them all. The bound requires no estimate for the dimension of a Hecke orbit.

## The series and the density

For a nontorsion algebraic unit with minimal polynomial $P$, let $P^{[j]}$ have the $j$th powers of its roots with multiplicity. Write $G_j=\min_P 2^{\deg P}\|P^{[j]}\|_1$, where the norm sums absolute coefficients. The degree-ten benchmark is the Lehmer polynomial. A first drop means its score loses at some dyadic width at least 64. Define
~~~math
 c_m=(G_{64m^6}/1024)\bmod2,\qquad
 A_n=\sum_{m\mid n}m c_m,\qquad
 L(z)=\frac54+\sum_{n\ge1}A_n q^n,\qquad q=e^{2\pi iz}.
~~~
The established arithmetic alternatives are $c_m=\mathbf1_{31\nmid m}$ at the benchmark and finite support with $c_1=1$ after a first drop. The first alternative gives the weight-two Eisenstein series $(31E_2(31z)-E_2(z))/24$. For distinct sufficiently large primes $p,r$, the second gives $A_p=A_{pr}=1$. Only the divisors $1,p,r,pr$ enter. In both alternatives $c_m=0$ on multiples of 31, which gives the exact Hecke relation $A_{31n}=A_n$ for every $n\ge1$. [Arithmetic alternatives and origin of level 31](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

For a fixed comparison form $f=\sum a_nq^n$ on $\Gamma_0(N)$ as above, take $p,r$ uniformly among **ordered distinct** primes in $(X,2X]$ away from $2N$. Write $D_2(f)$ for the limiting fraction with $a_{pr}\not\equiv A_{pr}\pmod2$ and $D_1(f)$ for the corresponding prime fraction. Both limits exist. After a drop,
~~~math
 D_2(f)\ \ge\ \max\left\{1-2D_1(f),\;
                   \frac{1+3(1-2D_1(f))^2}{4}\right\}\ \ge\ \frac14.       \tag{1}
~~~
At the benchmark $D_2=D_1=0$ is attained by $\Delta(z)+\Delta(31z)$. Indeed $\bar\Delta(q)=\sum_{j\ge1,\ j\ {\rm odd}}q^{j^2}$ modulo two. On odd coefficients the divisor formula then gives precisely $\bar\Delta(q)+\bar\Delta(q^{31})$, since $A_n=\sigma_1(n/31^{v_{31}(n)})$. The quarter is a proved lower bound. Optimality over modular forms is open. Each form is held fixed while taking its density. The lower bound then holds even after taking the infimum over weights and levels. [Discriminant modulo two](https://arxiv.org/abs/1204.1036) · [Earlier finite-window bound in terms of Hecke rank](../2026-12-15/the-hecke-rank-of-the-first-drop-series-on-prime-pairs.md)

## From Fourier coefficients to two uniform group elements

Write the good-index coefficients of $f$ in a simultaneous eigenbasis in characteristic zero, over a number field. For normalized cuspidal constituents use their two-dimensional 2-adic Galois representations $\rho_i$. For Eisenstein constituents take the sum of their two characters, including the cyclotomic factor in weight $k$. All determinants equal $d=\chi_{\rm cyc}^{k-1}$ by triviality of the character of $f$. Old dilations by a divisor of $N$ greater than one have zero coefficient at all indices coprime to $N$. The exceptional weight-two combination $E_2(z)-sE_2(sz)$ has the ordinary divisor-sum coefficients up to a constant at those indices, supplied by $1\oplus\chi_{\rm cyc}$. The decomposition scalars belong to a number field since the Fourier expansions are algebraic and determine a form. [Modular Galois representations](https://math.stanford.edu/~conrad/modseminar/pdf/L01.pdf) · [Eisenstein series and their good coefficients](https://wstein.org/books/modform/modform/eisenstein.html)

Use the decomposition scalars $b_i$ to form the continuous class function $T(g)=\sum_i b_i\operatorname{tr}\rho_i(g)$ on the absolute Galois group of $\mathbb Q$. Its value on every good arithmetic Frobenius at $p$ is $a_p\in\mathbb Z$. By density and closedness, $T$ takes values in $\mathbb Z_2$ everywhere, even if individual $b_i$ have denominators at two. Its reduction $t$ modulo two factors through a finite Galois group $G$ by continuity and compactness.

For two distinct good primes take Frobenius lifts $g,h$ above $p,r$. Multiplicativity in each constituent and the two-by-two Cayley–Hamilton identity give
~~~math
 a_{pr}=T(gh)+d(h)T(gh^{-1}).
~~~
The determinant is common to the constituents and is an odd 2-adic unit, so reduction gives $a_{pr}\bmod2=t(gh)+t(gh^{-1})$. The resulting pair function is invariant under independent conjugations of $g,h$. Indeed over the 2-adics its lift is the sum of products of constituent traces, which has that invariance. The Chebotarev prime number theorem puts uniform mass on group elements for the purpose of class functions, also on dyadic prime intervals by subtraction. Taking two independent primes gives the product distribution, and omitting equal primes costs $o(1)$. This proves existence of the limits in both arithmetic alternatives. [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)

## The square of a uniform group element

Let $g,h$ be independent uniform elements of $G$. After a drop, $D_1=\Pr(t(g)=0)$ and $D_2=\Pr(t(gh)=t(gh^{-1}))$. Both $gh$ and $gh^{-1}$ are uniform, so the probability that at least one of their two bits is zero is at most $2D_1$. This gives the first lower bound in (1).

For the second put $v(g)=(-1)^{t(g)}$ and use the probability inner product on $G$. Define $Kv(u)=\mathbb E_h v(uh^2)$. Changing variables to $u=gh^{-1}$ gives
~~~math
                  2D_2-1=\langle v,Kv\rangle.
~~~
The distribution of $h^2$ is conjugacy invariant and invariant under inversion. On an irreducible complex representation of dimension $b$ and character $\chi$, the convolution operator $K$ has eigenvalue $\nu/b$, where $\nu=|G|^{-1}\sum_h\chi(h^2)$. To see the possible signs, the difference of the characters of the symmetric and exterior squares at $h$ is $\chi(h^2)$. Averaging counts the difference of the dimensions of their invariant subspaces. By Schur's lemma an irreducible has at most one invariant bilinear form up to scale. A negative indicator requires a nondegenerate alternating form, so $b\ge2$. Every eigenvalue is therefore at least $-1/2$ and constants have eigenvalue one. [Frobenius–Schur indicator](https://math.mit.edu/~etingof/cltrunc.pdf#page=34)

The constant projection of $v$ has squared norm $(1-2D_1)^2$ and $\|v\|_2=1$. This gives $2D_2-1\ge (1-2D_1)^2-\tfrac12(1-(1-2D_1)^2)$, proving (1).

## What happens if the characters can vary within a form

The trivial-character hypothesis has a concrete effect. In the finite-support case there are weight-twelve forms on $\Gamma_1(3^a)$ with integer coefficients, first coefficient one, and limiting semiprime discrepancy tending to zero. The same forms have prime discrepancy tending to zero.

Take $a\ge2$, $Q=3^a$, and $B=(\mathbb Z/Q\mathbb Z)^\times/\{\pm1\}$ of odd order $b=3^{a-1}$. For each nontrivial character $\chi$ of $B$, use its primitive Dirichlet character in the weight-twelve Eisenstein series $E_{12,\chi,1}$ with coefficient $\sum_{d\mid n}\chi(n/d)d^{11}$. Its constant is zero since its first character is nontrivial. Put
~~~math
              H_a=(2-b)\Delta+\sum_{\chi\ne1}E_{12,\chi,1}.
~~~
This sum has weight twelve on $\Gamma_1(Q)$ and first coefficient one. Its coefficients are algebraic integers fixed by Galois and hence are integers. For $n$ odd and coprime to three, character orthogonality modulo two gives
~~~math
 [q^n]H_a\equiv\#\{d\mid n:[d]=1\text{ in }B\}\pmod2 .
~~~
Indeed the nontrivial-character sum at $d$ reduces to $1+\mathbf1_{[d]=1}$, and $\Delta\bmod2$ cancels the parity of the divisor count. [Eisenstein coefficient and constant-term conventions](https://wstein.org/books/modform/modform/eisenstein.html)

At a prime $p$ the resulting parity misses the eventual target one precisely when $[p]=1$. At a product $pr$ of distinct large primes the error occurs when any of $[p],[r],[pr]$ equals one. Any two of these equalities imply all three, in which case there is still an error. Uniform independent classes in $B$ therefore give the exact discrepancy pair
~~~math
               D_1(H_a)=1/b,\qquad D_2(H_a)=3/b-2/b^2.
~~~
Thus even simultaneous agreement on almost every prime and almost every product of two primes is available after a drop if forms may mix these characters. In (1) the common determinant is what prevents that construction.

## The positive-gap version

Fix $1<s\le2$, and in the divisor sum replace $c_m$ by $\mathbf1_{m\ {\rm odd},\ G_m\ge s^m}$. If every nontorsion unit has measure at least $s$, every odd index is selected and $\Delta$ matches the resulting parities at every odd index. If some $P$ has smaller measure, then $G_m\le4^{\deg P} M(P)^m<s^m$ eventually, and $G_1\ge 4>s$ keeps the index one. The target at every sufficiently large product of distinct primes is again one, so the same quarter bound applies. Thus a single fixed threshold and a single form with limiting agreement strictly greater than $3/4$ would prove a positive Mahler gap. Establishing that agreement from the unrestricted minima is the missing step.

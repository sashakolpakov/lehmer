# Which modular forms can detect the first dyadic drop

For integer $`m\ge1`$, let $`G_m`$ be the minimum of $`2^{\deg P}L(P^{[m]})`$ over monic irreducible nontorsion integer unit polynomials. Here $`P^{[m]}`$ raises each root to its $`m`$th power and $`L`$ sums absolute coefficients. Let $`T_m`$ be the score of the degree-ten Lehmer polynomial. For $`j\ge6`$ set $`e_j=\mathbf 1_{G_{2^j}<T_{2^j}}`$. The established persistence theorem says that $`e_j`$ is either identically zero or one from some $`K\ge9`$ onwards and zero before $`K`$. Identical vanishing is equivalent to the degree-ten polynomial attaining the unrestricted infimum. [Persistence and its arithmetic consequence](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

If one constructs a classical holomorphic level-one modular form $`f`$ modulo two such that $`[q^{2^j}]f=e_j`$ for all $`j\ge6`$, the degree-ten polynomial attains the infimum. The weight can be arbitrarily large, provided the same form works for all widths. The arithmetic identification of the dyadic coefficients with $`e_j`$ is open.

## The level-one calculation

Every classical holomorphic level-one modular form modulo two has $`q`$-expansion $`f(q)=F(\Delta(q))`$ for a polynomial $`F(X)=\sum_{s=0}^D a_s X^s`$ over $`\mathbb F_2`$. Write $`U_2(\sum b_iq^i)=\sum b_{2i}q^i`$. Since $`\Delta(q)=\sum_{r\ge1,\ r\text{ odd}}q^{r^2}`$ has only odd exponents, every odd power is killed by $`U_2`$. Frobenius gives $`U_2(\Delta^{2s})=\Delta^s`$. Consequently

~~~math
                  [q^{2^j}]F(\Delta)=[q]U_2^j F(\Delta)=a_{2^j}.
~~~

Every such trace eventually vanishes, and persistence gives the stated conclusion. Signs of the arithmetic test matter here. For $`j\ge6`$ the raw bit $`(G_{2^j}/1024)\bmod 2`$ equals $`1-e_j`$. Identifying that bit with the dyadic coefficients of a level-one form would instead imply that a smaller unit exists. [Level-one forms and the reduction of the discriminant](https://arxiv.org/abs/1204.1036) · [The raw score bit](how-far-a-winning-graeffe-degree-can-fall-at-later-widths.md#the-first-width-beyond-the-computed-table)

## A fixed level can realize every possible delay

The normalized weight-two newform $`g(q)=\eta(z)\eta(3z)\eta(5z)\eta(15z)`$ of level $`15`$ has $`a_1=1`$ and $`a_2=-1`$, with $`q=e^{2\pi i z}`$. The good-prime Hecke recurrence $`a_{2^{j+1}}=a_2a_{2^j}-2a_{2^{j-1}}`$ shows that every $`a_{2^j}`$ is odd. For every $`K\ge0`$, the form $`g^{2^K}`$ has the same level and weight $`2^{K+1}`$. Modulo two it equals $`g(q^{2^K})`$, so its coefficient at $`q^{2^j}`$ is zero for $`j<K`$ and one for every $`j\ge K`$. This realizes arbitrarily late persistent changes on a single level. [The normalized newform, coefficients and eta product](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/15/2/a/a/)

A bound on the dimension of a specified $`U_2`$-invariant space would restore a finite test. If the proposed $`f`$ lies in such a space of dimension $`d`$, the readings $`[q]U_2^{6+j}f`$ obey a constant-coefficient linear recurrence of order at most $`d`$ by Cayley–Hamilton. Zeros in its first $`d`$ positions force all later readings to vanish. This uses consecutive dyadic readings once their modular realization is proved.

# What the parity masks of actual stride witnesses force at the original multiplier

Put $n=\lfloor\log_2p\rfloor$. Fix $B>0$ and choose $x\in\mathbb F_p^\times$. An observation consists of integers $1\le a\le n^B$, $1\le j\le\lfloor\log_3 n\rfloor$ and an actual integral polynomial $U$ of degree below $n$ such that

```math
               (2-x^{2a})^j=U(x),\qquad \|U\|_1\le2^j.
```

For any nonempty collection of observations at the same mark, compute in $\mathbb F_2[T]$

```math
                   E_{a,j,U}=T^{2aj}+\overline U(T).
```

Take the monic gcd of all the nonzero $E$ and strip every factor of $T$ from it to obtain $G$. There is no test if every $E$ is the zero polynomial. This calculation needs only the positions of the odd coefficients of each supplied witness.

On one set of primes of relative natural density one, for all sufficiently large primes, every mark and every such collection satisfy the following. Write $K_2(x)$ for the reciprocal probability that two independent fair binary words on the original $n$ sites agree at $x$. Their support has at least $K_2(x)$ elements.

1. If $G=1$, then $K_2(x)\ge p^{1-o(1)}$, with no order condition.
2. If $G$ divides $T^q-1$ and $`\mathop{\mathrm{ord}}_p(x)\nmid2q`$, then

   ```math
    K_2(x)\ge\left(2^{-\lceil n/q\rceil}
             +2^{-n}\exp(O_B(n^{\log_3 2}\ln n))\right)^{-1}.         \tag{1}
   ```

   This holds simultaneously for all positive $q$, without an enumeration of their sizes. For fixed $q$ it gives exponent at least $1/q$. A nonconstant $G$ always divides $T^q-1$ for some $q\le2^{\deg G}-1$, because $T$ is a unit of the finite ring $\mathbb F_2[T]/(G)$. The order test applies to the $q$ used in (1).

In particular consider two strides $a,a+b$ at the same $j$. Shift the first parity mask by **$`2bj`$** sites and compare it with the second, padding both by zero. If they differ at exactly one site, conclusion 1 holds. If they differ at exactly two sites separated by $q$, conclusion 2 holds. Indeed adding $T^{2bj}E_{a,j,U}$ and $E_{a+b,j,V}$ cancels the two leading monomials. What remains is respectively a monomial or a monomial times $1+T^q$. The comparison is a formal polynomial calculation. Shifted sites beyond $n-1$ are counted in the symmetric difference. The individual witnesses themselves use only the original $n$ sites. Also, a single observation with all coefficients even gives $G=1$.

## One common factor for all observations at the same mark

Fix a dyad $2^n<p<2^{n+1}$. Let $\rho=\log_3 2<1$. Enumerate the possible hosts

```math
                  F(T)=(2-T^{2a})^j-U(T).
```

There are at most $\exp(O_B(n^\rho\ln n))$ of them. Indeed $s=2^j\le n^\rho$, and the number of integer coefficient vectors of one-norm at most $s$ is at most $2^s\binom{n+s}s$ by stars and bars and a choice of signs on occupied positions. The number of stride and power choices is polynomial in $n$. Each host is a nonzero integer polynomial, since the binomial and witness have respective one-norms $3^j$ and at most $2^j$. Its degree is $O_B(n^B\ln n+n)$ and its one-norm is at most $n+n^\rho<p$. Its content cannot vanish at a dyadic prime.

Form a single list $\mathcal P_n$ of all distinct primitive irreducible nonconstant factors of every host, normalizing their leading signs. Its size is still $\exp(O_B(n^\rho\ln n))$. All degrees are polynomial in $n$ and $\ln M(P)\le\ln(n+n^\rho)$ for each factor by multiplicativity and the host one-norm bound. Delete dyadic primes dividing the resultant of **any two distinct factors anywhere in this list**. These resultants are nonzero. For $P,Q$ of degrees $d,e$ their log absolute values are at most

```math
                 de\ln2 + e\ln M(P)+d\ln M(Q)
```

by the product over root differences, including the leading coefficients. This deletes at most $\exp(O_B(n^\rho\ln n))=o(2^n/n)$ primes. At a remaining prime, each observed host vanishes at $x$, hence some factor vanishes there. At most one factor from the entire list can vanish at that $x$ because every cross-resultant is a unit modulo $p$. Consequently one and the same $P$ divides all the observed hosts in characteristic zero. This conclusion is simultaneous for arbitrary subcollections, including lists chosen after seeing the prime, the mark and the coefficient vectors.

## Parity implies injectivity on an arithmetic progression

Let $\alpha$ be a root of this $P$. Suppose first that it is an algebraic unit. Normalize $P$ to be monic. Its constant coefficient is $\pm1$. By Gauss's lemma it divides each observed host over $\mathbb Z[T]$, so its full monic reduction $\bar P$ divides each $E$ over $\mathbb F_2[T]$, even if $\bar P$ is reducible or has repeated factors. Since $\bar P(0)=1$, stripping the powers of $T$ preserves this divisibility. If $G=1$, a unit factor is impossible.

If $G\mid T^q-1$, division by the monic $P$ gives $\alpha^q\equiv1\bmod2\mathbb Z[\alpha]$. Write $\beta=\alpha^q=1+2\gamma$. When $\beta^2\ne1$, the nonzero algebraic integer $(\beta^2-1)/4=\gamma(1+\gamma)$ has absolute norm at least one. Over a number field of degree $D$ containing $\beta$ this gives

```math
            4^D\le |N(\beta^2-1)|
                \le 2^D\exp(2D h(\beta)).
```

Here $h$ is the absolute logarithmic height. Thus $h(\beta)\ge(\ln2)/2$. The case $\beta^2=1$ would give $P\mid T^{2q}-1$ and $x^{2q}=1$, contrary to the order hypothesis. A nonzero signed difference vanishing at an algebraic unit forces all its conjugate radii strictly between $1/2$ and $2$. Compare the leading digit with the remaining geometric sum and then reverse the word after trimming its zero end digits. For a unit, its height is half the conjugate average of the absolute logarithmic radius. Such a signed relation would give $h(\beta)<(\ln2)/2$, a contradiction.

All binary words at $\alpha^q$ are therefore distinct at every width. The $\lceil n/q\rceil$ sites $0,q,2q,\ldots<n$ have distinct binary readings at $\alpha$. Conditioning on all other bits in two independent words gives native collision probability at most $2^{-\lceil n/q\rceil}$ because the uniform independent progression endpoint has that largest atom. For a nonunit factor all binary readings at the original $\alpha$ are distinct: a nonzero signed relation, after trimming monomials, is monic up to sign with constant coefficient $\pm1$. The possible zero-root factor never marks $x\ne0$. Thus the native collision probability for nonunits is $2^{-n}$.

## The collision estimate after reduction

Draw the signed difference $W$ of two independent fair binary words of width $n$. For each $P\in\mathcal P_n$ with $P\nmid W$, charge every dyadic prime dividing $`\mathop{\mathrm{Res}}(P,W)`$. The nonzero resultant has log absolute value at most $(\deg P)\ln n+n\ln M(P)$. This follows by bounding $|W(z)|\le n\max(1,|z|)^{n-1}$ at each root, with the Mahler measure also accounting for a nonmonic leading coefficient. The identically zero $W$ makes no charge. Summing over the list gives total expected charge at most $J_n=\exp(C_B n^\rho\ln n)$ for a sufficiently large constant $C_B$.

Delete primes where the expected charge at that prime exceeds $2^{-n}n^3J_n$. Markov's inequality deletes at most $2^n/n^3$ primes. For each remaining $p,x$ and its common $P$, every modular collision either is native at $\alpha$ or gives such a charge. Thus the excess modular collision probability is at most $2^{-n}\exp(O_B(n^\rho\ln n))$. Adding the applicable native bound proves both assertions. The two dyadic deletion counts are $o(2^n/n)$ and their sums over preceding dyads give relative natural density one.

For example at every large prime where $x^2=2$, the two positive strides $a=1,2$ have witnesses $0$ and the constant $(-2)^j$. Both masks are zero, giving $G=1$ because each individual $E$ is a monomial. The proof covers integer coefficients at arbitrary positions with any pattern satisfying the same gcd test.

At a golden root $x^2=x+1$, take $a=j=1$ and $U=1-T$. Then $E=T^2+T+1$ divides $T^3-1$ modulo two, so (1) retains the fully injective native progression at stride three whenever $x^6\ne1$.

# Counting zero products at the original prime width

For integer rescalings the optimized probability of a product fitting in a longer word has a formula involving just a finite ring. We prove a matching lower bound by averaging shifts of the two factors. We also evaluate the exponent for **every squarefree modulus**, including primes dividing the discriminant, and for **every modulus coprime to the index of the order**, including prime powers.

## The formula

Use the [irreducible selection](selecting-an-irreducible-polynomial-at-the-original-prime-width.md) with $n=2^j$ the bit length of $p$, $B$ the minimizing binary set on the first $n$ powers, $C$ the binary set on the first $2n$ powers, $S=\ln|B|$ and $Q=2S-\ln|C|$. Let $\alpha$ be the minimizing lift, $P$ its minimal polynomial, $d=\deg P$, $O=\mathbb Z[\alpha]$, and $K=\mathbb Q(\alpha)$. Uniformly for positive integers $r,L$ with

~~~math
                     n/\sqrt d\le rL\le n^2
~~~

put

~~~math
 \begin{aligned}
   \Pi_r(L)&=\max_{u,v\in B,\ z\in\mathbb F_p}
      \Pr_{a,b\in B}\{(a-u)(b-v)\in z+r\cdot (LC)\},
   \\ R_r&=O/rO=(\mathbb Z/r\mathbb Z)[T]/(P),
   \\ G_r&=\frac1{|R_r|}\sum_{x\in R_r}|\{y\in R_r:xy=0\}|.
 \end{aligned}
~~~

Here $LC$ is the sumset of $L$ copies, and $r\cdot$ is scalar multiplication. All draws from a set are independent and uniform among its distinct values. The one-element ring has $G_1=1$.

**Theorem.** Along this sequence of widths,

~~~math
 \boxed{\displaystyle
                \ln\Pi_r(L)=-d\ln r+\ln G_r+o(Q).}                    \tag{1}
~~~

The function $G_r$ is multiplicative for coprime moduli. Put $I_r=[\mathcal O_K:O+r\mathcal O_K]$, a divisor of $[\mathcal O_K:O]$. Then

~~~math
        0\le\ln G_r\le\ln I_r+O(d),\qquad
             r\ {\rm squarefree}\quad\Longrightarrow\quad
                      \ln G_r=O(d).                                  \tag{2}
~~~

In particular if $r$ is squarefree or coprime to the order index, then $\ln\Pi_r(L)=-d\ln r+o(Q)$. The same holds when every prime dividing the index occurs at most once in $r$. A gain of size $\epsilon Q$ over $-d\ln r$ needs prime powers at the index primes. More quantitatively, if $b$ is the part of $r$ supported on index primes occurring at least twice, the gain is at most $\ln I_b+o(Q)$.

### A lower bound valid for arbitrary input measures

Let $R$ be any finite commutative ring. Write $Z$ for the probability of zero product for two uniform elements. For independent draws $a,u$ from a probability law $\mu$ on $R$ and $b,v$ from a possibly different law $\nu$,

~~~math
                   \Pr((a-u)(b-v)=0)\ge Z .                           \tag{3}
~~~

Indeed, given $w=a-u$, the conditional probability equals the collision probability of $wb$ and $wv$. This is at least $1/|wR|$ by Cauchy–Schwarz, which is the probability that $wc=0$ for uniform $c$. Condition now on $c$ and use the same argument for $ca,cu$. Averaging gives (3).

Conversely, for two independent uniform elements of $R$, zero is a most probable product, since for each fixed first factor any nonempty fiber has size equal to the kernel. Consequently if $\mu$ and $\nu$ have largest atoms at most $D_1/|R|$ and $D_2/|R|$, then the probability of any prescribed product, after arbitrary fixed shifts of the factors, is at most $D_1D_2 Z$.

### From the finite ring back to one translate

Let $A,C_0$ denote the native binary sets of widths $n,2n$ at $\alpha$. By [the lifting assertion](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime), reduction preserves all the relevant equalities, including those between two differences of the form
$(a-u)(b-v)-rc$ with $c\in LC_0$. Thus a common translate in the prime field gives one residue of the products in $R_r$. The arbitrary translate itself need not have a small representative.

By the [ideal fiber bound (1)](lifting-masks-at-the-actual-log-support.md#result) at $rO$, the largest atom of $A$ modulo $rO$ is at most $\exp(-d\ln r+o(Q))$, since $d\ln r=o(S)$ and the entire nontorsion part is $P$. This gives the upper bound in (1) by the preceding observation, with $Z=G_r/r^d$.

For the lower bound, choose $u,v$ in $A$ so that the fraction of pairs with zero product modulo $rO$ after shifting is at least $Z$. Such shifts exist by (3). For those pairs let $Y$ be the set of possible values of $(a-u)(b-v)-rc$ over all $c\in LC_0$. Every element is in $rO$. Adding arbitrary digits below $r$ on the first $d$ powers gives $r^d|Y|$ distinct elements. They all lie in a translate of

~~~math
                     (A-A)(A-A)+(2rL)C_0 .
~~~

By the [product covering (4)](combinatorial-coverings-for-products-of-binary-sums.md#covering-products-in-the-remainder-space) before reduction and the [volume formula (5)](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#volumes-at-both-widths),

~~~math
           \ln |Y|+d\ln r\le 2S-Q+d\ln(rL)+o(Q).
~~~

Here $rL\ge n/\sqrt d$ absorbs the extra radius in the covering into $O(d)=o(Q)$. The digit count (3) in the selection gives $\ln |Y|\le\ln|LC_0|+o(Q)$. Each successful pair supplies $|LC_0|$ different values in $Y$, so a single value accounts for at least $Z\exp(-o(Q))$ of all pairs. Reducing gives the lower bound in (1). This is the [finite congruence argument](native-coverings-for-products-of-two-binary-words.md#a-finite-congruence-test-for-products) with a single irreducible polynomial at both alphabets.


## The cost of changing the order

Coprime multiplicativity follows by the Chinese remainder theorem. To prove the first bound in (2), let $a$ be any lift in $O$ of a residue modulo $rO$. The kernel size of multiplication by $a$ in $R_r$ equals

~~~math
                       [O:aO+rO].
~~~

This index is at most $N(a\mathcal O_K+r\mathcal O_K)$. For nonzero $a$, put $y=a/r$. Then
$`[O:aO+rO]=r^d/[O:\{v\in O:yv\in O\}]`$. The denominator is at least the norm of $`\{v\in\mathcal O_K:yv\in\mathcal O_K\}`$ by the [local Smith form argument](the-price-of-multiplying-into-a-longer-word.md#a-lattice-of-full-rank). The resulting upper bound is the stated ideal norm. For $a=0$ both are $r^d$.

In $\mathcal O_K/r\mathcal O_K$, a uniform element of $O/rO$ maps to the uniform law on a subgroup of index $I_r$. Since the norm above depends only on that image, averaging gives

~~~math
                 G_r\le I_r\prod_{\mathfrak p^k\parallel r\mathcal O_K}
                         (1+k(1-1/N\mathfrak p)).                     \tag{4}
~~~

Indeed the truncated valuation of a uniform element is at least $i$ with probability $(N\mathfrak p)^{-i}$ for $1\le i\le k$. Summing its norm contributions gives the factor displayed. Equality holds when $I_r=1$ since the map between rings of equal size is then bijective.

### A uniform bound for the number of ideal divisors

In our application $\ln d=\ln n-O(\ln j)$, since $Q\gg n(\ln j)^3/j^4$ while $Q\ll d\ln n$ by the selection. In particular $\ln r=O(\ln d)$. We show more generally that every nonzero integral ideal $\mathfrak m$ of $\mathcal O_K$ with $\ln N\mathfrak m=O(d\ln d)$ has at most $\exp(O(d))$ ideal divisors, with constants depending only on the constant in the norm bound. Here we use the upper bound

~~~math
        \ln [\mathcal O_K:O]\le \tfrac12\ln|\mathop{\mathrm{disc}}P|
                                  \le (d/2)\ln d+(d-1)H=O(d\ln d).
~~~

For prime ideals of norm above $d^{1/8}$, the sum of the exponents in $\mathfrak m$ is $O(d)$, which suffices since $k+1\le 2^k$ for $k\ge1$.

For smaller norms fix a rational prime $q\le d^{1/8}$. Group the prime ideals over it of norm at most $d^{1/8}$ by the monic minimal polynomial $f$ of the reduction of $\alpha$ over $\mathbb F_q$. The number of possible $f$ is at most $2d^{1/8}$ by summing $q^i$ up to $i=\lfloor\ln(d^{1/8})/\ln q\rfloor$. If a group has $m\ge2$ members and $f$ has degree $l$, write $u=\lfloor m/2\rfloor$. Project $\mathcal O_K$ onto the product of $\mathcal O_K/\mathfrak p^u$ over the group. The image is the whole product, of size at least $q^{lum}$. But $O$ maps to at most $q^{lu^2}$ elements. In fact $q^u$ and the $`u`$th power of a monic lift of $f$ evaluated at $\alpha$ both vanish. Thus

~~~math
          lu(m-u)\ln q\le \ln[\mathcal O_K:O],
                     \qquad m\ll\sqrt{d\ln d}.
~~~

Over all such $q$ and $f$ this gives $O(d^{3/4}\sqrt{\ln d})$ prime ideals. Each adds only $O(\ln d)$ to the log number of ideal divisors, since every exponent is $O(d\ln d)$. Their total cost is $o(d)$. This proves the ideal divisor estimate and therefore (4) gives the first bound in (2).

## A squarefree modulus needs no index term

At a rational prime $q$ factor $P\bmod q=\prod f^{e_f}$ into powers of distinct monic irreducibles. Then

~~~math
                G_q=\prod_f\left(1+e_f(1-q^{-\deg f})\right).
                                                                         \tag{5}
~~~

This uses the truncated valuation in $\mathbb F_q[T]/f^{e_f}$ exactly as in (4). In particular multiplicities modulo $q$ are fully included.

For squarefree $r$ sum the logarithms of (5) over $q\mid r$. When $q^{\deg f}>d^{1/8}$ each summand is at most $e_f\le8 e_f(\deg f)\ln q/\ln d$. Their total is at most $8d\ln r/\ln d=O(d)$. There are at most $2d^{1/4}$ pairs $(q,f)$ with $q^{\deg f}\le d^{1/8}$ by the polynomial count above. Each contributes at most $\ln(1+d)$, giving $o(d)$ in total. This proves (2). For a mixed modulus use multiplicativity on the coprime factors supported on the three indicated sets of primes.

## Consequence for the probability test

Take $1\le L\le n/\sqrt d$ and $r=\lceil n/(L\sqrt d)\rceil$. Put $W=d\ln(n/\sqrt d)$. Then (1) gives the concrete lower bound

~~~math
                 \ln\Pi(L)\ge -W+d\ln L+\ln G_r-o(Q)
~~~

for the unrestricted product test, since $d=o(Q)$. The same lower bound applies with any $r$ within a bounded factor above $n/(L\sqrt d)$. By (2) and [the comparison with the polynomial discriminant (8)](the-price-of-multiplying-into-a-longer-word.md#locating-the-digit-threshold),

~~~math
  \ln G_r\le \ln[\mathcal O_K:O]+o(Q)
            =g_P-g_K+o(Q)\le W-Q-g_K+o(Q).
~~~

Thus the best possible improvement from these integer rescalings is limited by the index. In particular, knowing only the number of residues gives the log probability up to an additive $o(Q)$ error for every squarefree modulus in the stated interval. To close the uniform growth argument one still needs an estimate beyond this evaluation of the integer rescalings.

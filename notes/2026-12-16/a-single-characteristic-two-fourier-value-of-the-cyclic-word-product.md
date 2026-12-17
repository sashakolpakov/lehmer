# A single characteristic-two Fourier value of the cyclic word product

Let $p$ be any odd prime and $a_0,\ldots,a_{n-1}$ any nonempty list of nonzero residues. The ordinary application takes $n=\lceil\log_2p\rceil$ and $a_j=x^j$. Let $O$ be the set of residues having an odd number of binary subset-sum representations, and put $W=|O|$. Every member of $O$ is an ordinary subset sum. Take a primitive $p$th root $\zeta$ in $\overline{\mathbb F}_2$ and form the single nonzero field element

~~~math
    \lambda=\prod_{j<n}(\zeta^{a_j/2}+\zeta^{-a_j/2}),\qquad
    t=[\mathbb F_p^\times:\langle 2,-1\rangle].
~~~

Division by two in an exponent means division in $\mathbb F_p$. The following hold at **every** prime, for any choice of primitive root.

* If $\lambda\in\mathbb F_{2^k}$, then $(1+W^k)^t\ge p$.
* If $\lambda^{2^d+1}=1$ for any $d\ge1$, then $(1+W^2)^t\ge p$. If $\lambda^{2^d}+\lambda=1$, then $(1+2W)^t\ge p$. The exponent $d$ may grow arbitrarily with the prime. These are respectively the norm-one and trace-one conditions from $\mathbb F_{2^{2d}}$ to $\mathbb F_{2^d}$; either displayed identity itself implies membership in the larger field.

For example, at index two a single norm-one value gives $W\ge(\sqrt p-1)^{1/2}$ and a single trace-one value gives $W\ge(\sqrt p-1)/2$. The number of possible norm-one or trace-one values can grow without bound.

## A product of cyclic shifts in frequency

Work in $\mathbb F_2[T]/(T^p-1)$. Put $h=(\sum_j a_j)/2$ and

~~~math
 C=T^{-h}\prod_{j<n}(1+T^{a_j})
    =\prod_{j<n}(T^{a_j/2}+T^{-a_j/2}),\qquad C_b=C(\zeta^b).
~~~

The support of $C$ is $O-h$. Its value at one is zero. Each $C_b$ for $b\ne0$ is nonzero because no $ba_j$ vanishes modulo $p$. Also $C_{-b}=C_b$ and $C_{2b}=C_b^2$.

Let $P(Y)=1+\sum_{e\in D}Y^e\in\mathbb F_2[Y]$ with $D$ a finite set of positive integers. Define $Z=\{b\in\mathbb F_p^\times:P(C_b)=0\}$. If $j$ multiplicative translates of $Z$ cover all but $s$ members of $\mathbb F_p^\times$, then

~~~math
            p\le(s+1)\left(1+\sum_{e\in D}W^{\operatorname{wt}_2(e)}\right)^j.       \tag{1}
~~~

Here $\operatorname{wt}_2(e)$ counts the ones in the binary expansion of $e$. To prove it, put $B=P(C)$. A power $C^{2^l}$ permutes the $W$ occupied positions by multiplication by $2^l$. Thus $C^e$ is the product of $\operatorname{wt}_2(e)$ dilates, and $B$ has at most the number of occupied positions inside the parentheses of (1). Multiply $j$ polynomials $B(T^u)$ with $u$ the inverses of the covering multipliers. The product $G$ is one at $T=1$, and is zero at all but at most $s+1$ of the $p$ roots of unity. Its coefficient support has size at most the indicated parenthesis to the $j$th power.

If $s=0$, interpolation gives $G=1+T+\cdots+T^{p-1}$ exactly. In general multiplication by $G$ in the cyclic group ring has rank at most $s+1$, by diagonalizing over $\overline{\mathbb F}_2$. Its columns are the translates of its coefficient vector. A basis of these columns must collectively have a nonzero in every coordinate, because some translate is nonzero in each coordinate. Thus $p\le\operatorname{rank}(G)\,|\operatorname{supp}G|$, proving (1). The two-coset case uses the same product argument as the minimum odd weight bound for binary duadic codes. [Duadic codes and the square-root bound](https://cse.hkust.edu.hk/faculty/cding/JOURNALS/ffa231.pdf#page=5)

Since the coefficients of $P$ are binary, its passing set $Z$ is stable under both multiplication by two and negation. If just $P(\lambda)=0$, then $Z$ contains the subgroup $\langle2,-1\rangle$. Its $t$ translates cover the whole group. For the three tests at the start take $P=1+Y^{2^k-1}$, $1+Y^{2^d+1}$ and $1+Y+Y^{2^d}$, respectively. This proves all three bounds. More generally one may select a primitive root witnessing the equation on any desired coset. If $P(C_b)=0$ for all but $p^{1-\eta}$ nonzero frequencies, (1) applies with $j=1$ irrespective of the index $t$. Conversely, whenever $W=p^{o(1)}$, the complement of any fixed number of translates of $Z$ contains $p^{1-o(1)}$ frequencies for each fixed bound on the number of terms of $P$ and the binary weights of its exponents. The exponents themselves can grow.

## Exact symmetry of the representation parities

For the subfield test there is an improvement if it passes at every nonzero frequency. In that case $C^{2^k-1}$ is one there, and zero at $T=1$. Interpolation gives

~~~math
           C^{2^k-1}=T+T^2+\cdots+T^{p-1},\qquad W^k\ge p-1.             \tag{2}
~~~

In particular, if the centered odd-representation set is stable under doubling then it consists of **every nonzero residue**. Its uncentered version omits just $h$. More generally any affine symmetry $2^kO=O+u$ gives $W^k\ge p-1$, without a prescribed translation. Indeed the uncentered group ring product $R=T^hC$ satisfies $R^{2^k}=T^u R$. At every nontrivial character $R$ can be canceled, so $R^{2^k-1}=T^u(T+\cdots+T^{p-1})$. The same proof gives $1+W^k\ge p/(s+1)$ if this affine symmetry holds at all but $s$ nontrivial characters, by applying the rank bound to $R^{2^k-1}+T^u$.

If the trace-one test passes everywhere outside zero, interpolation gives $C+C^{2^d}=T+\cdots+T^{p-1}$. The centered odd set misses zero: complementing every binary word pairs representations of $h$ without fixed words. Its symmetric difference with its $2^d$ dilate therefore equals the entire punctured group, so the two sets partition it and $W=(p-1)/2$ exactly. At $p=5$, $x=2$ the centered odd set is $\{2,3\}$ and doubling gives $\{1,4\}$, realizing this case. The everywhere norm-one condition similarly gives $C^{2^d+1}=T+\cdots+T^{p-1}$ and $W^2\ge p-1$.

There is an input-side condition for (2). If multiplication by $2^k$ permutes the multiset of classes $\{\pm a_j\}$ in $\mathbb F_p^\times/\{1,-1\}$, the centered factors show that $C^{2^k}=C$. At geometric sites the classes traverse an integral number of full cycles if $x$ has order $n$ or $2n$. In those cases $2^k\in\langle x,-1\rangle$ suffices. The same condition holds whenever the order of the class of $x$ modulo sign divides the window length and $2^k\in\langle x,-1\rangle$. In any of the one-value tests the index $t$ can also be replaced by the index of the group generated by $2,-1$ and all scalars permuting this multiset of sign classes. Such a scalar fixes the centered product by permuting its factors, hence preserves the passing frequencies.

## A primitive-root test which passes at half of the frequencies

At $p=17$, $x=5$, the ordinary window is $1,5,8,6,13$, and $h=8$. Multiplying the five binary factors gives $O=\{0,2,4,12,14,16\}$. Thus the centered polynomial is

~~~math
              C=T^4+T^6+T^8+T^9+T^{11}+T^{13}.
~~~

Over $\mathbb F_2$ one finds

~~~math
       \gcd(C+1,\,1+T+\cdots+T^{16})=1+T+T^2+T^4+T^6+T^7+T^8.
~~~

This degree-eight polynomial is irreducible since the order of two modulo 17 is eight and its roots are primitive seventeenth roots. Choosing $\zeta$ from it gives $\lambda=1$. The other eight primitive roots fail the test, although (1) with two translates still applies.

The bounds establish growth wherever the specified spectral identities hold. A bounded covering number or a suitable low-cost identity for every high-order multiplier remains open.

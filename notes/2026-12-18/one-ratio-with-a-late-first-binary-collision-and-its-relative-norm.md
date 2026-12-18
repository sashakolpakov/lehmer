# One ratio with a late first binary collision and its relative norm

For a nonzero element $x$ of a field let $S_n(x)$ be the subset sums of $1,x,\ldots,x^{n-1}$, put $Y_n(x)=|S_n(x)|$ and $D_n(x)=S_n(x)-S_n(x)$. Let $R_n(x)$ be the ratios of nonzero elements of $D_n(x)$. Write $Z_k$ for the nonzero multipliers at which two different binary words of width $k$ have equal values. They are the nonzero roots of nonzero signed words of width $k$, with coefficients in $`\{-1,0,1\}`$.

## One witness for the full gap

Fix $0<\kappa<\ln2/\ln3$. The following statement about prime fields would suffice for the full positive Mahler gap. For some fixed $c>0$ and every fixed integer $B\ge1$, on a density-one set of primes, every sufficiently large $p$ and every $x$ of multiplicative order above $p^{1/3}$ with $Y_n(x)\le e^{cn}$ admit a ratio $b$ such that

~~~math
 n=\lceil\log_2p\rceil,\qquad b\in R_n(x),\qquad
 Y_B(b)=2^B,\qquad Y_{\lfloor\kappa n\rfloor}(b)<2^{\lfloor\kappa n\rfloor}. \tag{1}
~~~

The prime set and the starting prime may depend on $B$. The small growth rate $c$ and the fraction $\kappa$ stay fixed. One may weaken $Y_B(b)=2^B$ to the disjunction $b\notin R_B(x)$ or $Y_B(b)=2^B$.

Fix a nontorsion unit $\alpha$, put $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$ and $H=\ln M(\alpha)$. Suppose $2H+\kappa\ln3<\ln2$. At every sufficiently large prime outside a relative-density-zero set, and every degree-one reduction $x$ of $\alpha$, all $b\in R_n(x)\cap Z_{\lfloor\kappa n\rfloor}$ lift to signed-word roots $z\in K$. In fact every pair $u,v\in D_n(\alpha)$ representing such a $b$ with surviving numerator and denominator has $W(u/v)=0$ for every signed word $W$ of the tested width vanishing at $b$.

For the proof, in $X=2^{n-1}<p<2X$ one has $|D_n(\alpha)|\ll_K n^d e^{(n-1)H}$ by packing the integral differences in the box with radii $n\max(1,|\sigma\alpha|)^{n-1}$. Disjoint translates of a bounded fundamental cell in the real embedding space fit in this box enlarged by a fixed constant in each coordinate. For every pair $u,v\ne0$ and every nonzero signed word of width $k=\lfloor\kappa n\rfloor$, discard divisors of $N_{K/\mathbb Q}(v^{k-1}W(u/v))$ when nonzero. Its logarithmic absolute value is $O_K(n^2+n\ln n)$. The number of discarded primes is at most $\exp(n(2H+\kappa\ln3)+O_K(\ln n))=o(X/\ln X)$ with a power saving. This proves the assertions uniformly over reductions by summing over dyads.

Every signed-word root is a unit whose conjugates have modulus strictly between $1/2$ and $2$, by dominance of the leading coefficient and reversal. Only finitely many occur in $K$, by the degree and elementary symmetric coefficient bounds. Each has a first collision of finite width. For the weakened version, keep only the roots that occur in $\bigcup_m R_m(\alpha)$ and fix one representation per root. Choose $B$ above all their representation and first collision widths. Exclude the finitely many prime divisors of the fixed numerators and denominators. Then every indicated $b$ already belongs to $R_B(x)\cap Z_B$.

If the gap fails, choose this one fixed $\alpha$ with $H<c$ and $2H+\kappa\ln3<\ln2$. Packing gives $Y_n(x)\le Y_n(\alpha)\ll_K n^d e^{nH}$, below $e^{cn}$ eventually. The primes splitting completely in the normal closure have positive density. Outside $o(X/\ln X)$ primes on each dyad, every reduction there has order above $p^{1/3}$, by taking the product of the nonzero norms of $\alpha^j-1$ for $1\le j\le(2X)^{1/3}$, of logarithmic size $O_K(X^{2/3})$. Intersecting with the prime sets for the one chosen $B$ gives the contradiction. Forcing (1) remains open. [High-order reduction at one prime](excluding-short-relations-at-a-power-of-the-original-slow-multiplier.md#a-sufficient-problem-about-one-finite-cyclic-group) · [Published finite-field formulation](https://discreteanalysisjournal.com/article/8306-on-the-lehmer-conjecture-and-counting-in-finite-fields)

## A uniform bound on how many ratios can collide

For fixed $\kappa$ as above there are constants $C,c_0>0$ and a single density-one set of primes such that at every sufficiently large retained prime and every $x$ of order at least $n$,

~~~math
 Y_n(x)\le e^{c_0 n}\quad\Longrightarrow\quad
 |R_n(x)\cap Z_{\lfloor\kappa n\rfloor}|
       \le \exp\!\left(C(\ln(3n))^{72}(\ln\ln(9n))^2\right).             \tag{2}
~~~

The bound is $p^{o(1)}$. More precisely, all these multipliers belong to a list depending only on $n,p$ together with the solutions of $b^v=x^u$ with $1\le v\le C\ln^5(3n)$ and $|u|\le Cn\ln^5(3n)$. The first list is the set of roots modulo $p$ of monic unit polynomials of degree at most $L=C\ln^{36}(3n)\ln\ln(9n)$ whose complex roots all have modulus below two. It is independent of the initial multiplier.

For the proof, take the marked unit $\alpha$ of degree $d\le n$ and $H\le1$ at the slow input. As in the uniform sieve for reversed powers, the possible polynomials for $\alpha$ have subexponential count in $n$, and the possible native ratios from its signed words number at most $Y_n(\alpha)^4$. Taking $c_0$ small enough, sieving against all $3^{\lfloor\kappa n\rfloor}$ signed words costs a power saving in $p$. This part of the sieve uses no condition on the reversed ratio. Consequently every short-colliding ratio lifts to a signed-word root $z\in K$. [Uniform catalogue and signed-word sieve](a-short-collision-at-a-ratio-and-its-value-on-the-reversed-powers.md)

Use absolute logarithmic height $h$ and put $D=[\mathbb Q(z):\mathbb Q]$. Jensen's formula gives $2D h(z)\le1+\ln(D+1)$. Indeed for the witnessing word with constant term of absolute value one, the sum of $\ln^+(r/|w|)$ over its roots is at most $-\tfrac12\ln(1-r^2)$ by the quadratic mean. Since $z$ is a unit, summing over its conjugates with $r^2=D/(D+1)$ gives the result. If $\alpha,z$ are multiplicatively independent, the two-height bound of Amoroso and Viada yields

~~~math
 H h(z)\ge(33600\ln(3d))^{-36}.
~~~

Combining this with Jensen first gives $D\ll\ln^{37}(3d)$, since $D\le d$. Substituting this back into $1+\ln(D+1)$ gives $D\le L$ upon choosing $C$ large enough. The number of candidate polynomials on this list is at most $\exp(O(L^2))$, since their coefficient sums are at most $3^L$ by the product bound. Each has at most $L$ residue roots. [Amoroso and Viada, Corollary 1.6](https://iris.unito.it/retrieve/0630f714-d1ca-4a2c-bf92-9b8e6623c880/Commentarii3.pdf#page=5)

If the units are dependent, choose a unit $\rho$ generating the saturation of the line through $\alpha$ modulo the roots of unity in $K$, so $\alpha=\xi\rho^a$, $z=\zeta\rho^b$ with $a\ne0$. This includes torsion $z$ by taking $b=0$. For $w=|\mu(K)|$ the relative height estimate gives $\varphi(w)|a|\ll H\ln^4(3d)$ and $\varphi(w)|b|\ll d h(z)\ln^4(3d)$. Here $w/\varphi(w)\ll\ln(3d)$ and $h(z)\le\ln2$. Thus $`z^{w|a|}=\alpha^{wb\mathop{\mathrm{sgn}}(a)}`$ gives exactly the stated exponent bounds at the marked prime. These equations add at most $O(n\ln^{15}(3n))$ roots, proving (2). [Relative height bound and roots-of-unity estimates](how-many-original-positions-a-colliding-ratio-must-use.md#independent-and-dependent-units)

## When many conjugates of the original unit lie on the unit circle

Let $\alpha$ be a reciprocal nontorsion unit and $\iota\alpha=\alpha^{-1}$ in $K=\mathbb Q(\alpha)$. Write $q$ for the fraction of embeddings $\sigma$ with $|\sigma\alpha|=1$. For *every* signed-word root $z\in K$ of degree $D$, either $z\iota z=1$ or

~~~math
                        q^2 D\ll \ln^2(2D).                              \tag{3}
~~~

The absolute constant is independent of $K$ and the word length. In particular, for any fixed $q_0>0$, whenever $q\ge q_0$ the exceptional $z$ outside the relative norm-one units have degree $O(q_0^{-2}\ln^2(2/q_0))$. They belong to one finite set of units independent of the field.

To prove (3), assume $q>0$ and $v=z\iota z\ne1$. At each of the indicated embeddings, $\sigma\iota$ is the complex conjugate of $\sigma$ because they agree on the generator $\alpha$. Thus $\sigma v=|\sigma z|^2>0$. In particular $v$ is nontorsion, and at least a fraction $q$ of its distinct conjugates are real, since all embeddings of $\mathbb Q(v)$ extend equally often to $K$. Set $e=[\mathbb Q(v):\mathbb Q]\le D^2$. One has $h(v)\le2h(z)\le(1+\ln(D+1))/D$. The real-root bound of Dubickas applied to the minimal polynomial of $v$ gives $q^2\le1.085^2 h(v)\ln e$ for all sufficiently large $e$. Its hypotheses at $0,1,-1$ hold since $v$ is a nontorsion unit. At bounded $e$ the positive minimum for nontorsion units of bounded degree and height bounds $D$, so an absolute constant covers those cases. This proves (3). The degree bound follows by inverting $D/\ln^2(2D)\ll q_0^{-2}$. [Dubickas, On algebraic numbers of small measure](https://doi.org/10.1007/BF02348822) · [Real-root bound, equation (5.1)](https://arxiv.org/pdf/2103.07126#page=16)

In prime fields, for a ratio represented by $U(x)/V(x)$ with nonzero forward and reverse readings, the native relative norm one condition gives $[U(x)/V(x)][U(x^{-1})/V(x^{-1})]=1$. The uniform transfer in (2) applies to every representing pair. Thus for inputs with a marked source having $q\ge q_0$, the short-colliding slopes whose reversed product differs from one have a bounded algebraic list independent even of $n$. In Salem fields of degree at least eight that list reduces to the golden units in the trace field. [Exact characteristic-zero classification](all-binary-collisions-in-a-salem-field.md) · [Exact counts at the degree-ten example](the-eighteen-short-collision-ratios-at-the-degree-ten-salem-number.md)

## Two possible values at the reversed ratio

If $q\ge\ln(30)/\ln(120)$, every signed-word root $z\in K$ satisfies
~~~math
                        \iota z=z\quad\text{or}\quad \iota z=z^{-1}.     \tag{4}
~~~
The threshold is approximately $0.710434$. To see this, suppose $\iota z\ne z$, and put $u=z\iota z$ and $w=u+u^{-1}-2$. These are algebraic integers since $z$ is a unit. At every embedding $\sigma$ the two distinct numbers $\sigma z$ and $\sigma\iota z$ are roots of the same signed word. The two-root bound gives $C^{-1}\le|\sigma u|\le C$ with $C=3\sqrt3/2$. Since $C+C^{-1}=31/(6\sqrt3)<3$, we get $|\sigma w|<5$ and $|\sigma(w-1)|<6$. At an embedding with $|\sigma\alpha|=1$, we have $\sigma u=|\sigma z|^2>0$, so $0\le\sigma w<1$ and $|\sigma(w(w-1))|\le1/4$. [Two-root bound, equation (2)](all-binary-collisions-in-a-salem-field.md#a-bound-for-the-product-of-two-roots)

With $d=[K:\mathbb Q]$, the absolute norm of $w(w-1)$ is bounded by $[4^{-q}30^{1-q}]^d\le1$. The bound is strict if $q<1$ by the strict inequality at the other embeddings, and if $q=1$ the displayed bound itself is below one. Hence $w=0$ or $w=1$. The second possibility would give $u=(3\pm\sqrt5)/2$, outside the allowed interval of moduli because $C+C^{-1}<3$. Thus $w=0$, giving $u=1$ and proving (4).

For $q\ge \ln(374)/(\ln(374)+\ln(64/45))$, approximately $0.943882$, the only signed-word roots with $z\iota z\ne1$ are among $\pm\phi,\pm\phi^{-1}$, where $\phi=(1+\sqrt5)/2$. By (4) we need only consider $\iota z=z$. Write $v=(z-z^{-1})^2$. At embeddings with $|\sigma\alpha|=1$, $\sigma z$ is real, and $1/2<|\sigma z|<2$ gives $0\le\sigma v<9/4$. On that interval $|t(t-1)(t-2)|\le45/64$. At every other embedding,
~~~math
 |\sigma v|\le |\sigma z|^2+|\sigma z|^{-2}+2<25/4,
 \qquad |\sigma(v(v-1)(v-2))|<(25\cdot29\cdot33)/64<374 .
~~~
The absolute norm of $v(v-1)(v-2)$ is therefore less than one by the same product argument, now with $(45/64)^q374^{1-q}\le1$. Thus $v$ is $0$, $1$ or $2$. The value $2$ was excluded by the two-root bound for this quartic in the Salem-field classification. The values $0$ and $1$ give $\pm1$ and the four golden-ratio units, respectively. [Classification of the three values](all-binary-collisions-in-a-salem-field.md#enumerating-the-collisions-and-proving-their-existence)

In particular, at the retained primes and slow multipliers of (2), suppose the marked source has $q\ge\ln(30)/\ln(120)$. Every short-colliding ratio $b\in R_n(x)\cap Z_{\lfloor\kappa n\rfloor}$ then satisfies $b'=b$ or $b'=b^{-1}$ at the reversed powers. Indeed the uniform sieve lifts $b$ to a signed-word root, and reversal carries the lift to $\iota z$. The density-one set may be intersected with the one giving well-defined reversal on every ratio. [Reversal of ratios](a-short-collision-at-a-ratio-and-its-value-on-the-reversed-powers.md#reversal-preserves-the-whole-partition-into-equal-sums)

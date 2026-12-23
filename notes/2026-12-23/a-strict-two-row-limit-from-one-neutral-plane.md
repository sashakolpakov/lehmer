# A strict two-row limit from one neutral plane

The [volume limit](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-counting-theorem) gives a strict improvement over the product of the order index and the embedding factors as soon as a single unit-circle conjugate is present. No assumption on the fraction of such conjugates is needed.

## The inequality

Take a nontorsion algebraic unit $\theta$ with $H=\ln M(\theta)$ and $b>0$ conjugates on the unit circle. Assume the binary central box property in the volume theorem, for example $H\le1/100$. Put $L=\mathbb Z[\theta]$ and $`A_n=\sum_{j=0}^{n-1}\{0,\theta^j\}`$. For every fixed $\beta\in\mathbb Q(\theta)^\times$,

~~~math
 \boxed{\displaystyle
   \lim_{n\to\infty}\frac{|A_n+\beta A_n|}{|A_n|}
       \ \ge\ [L+\beta L:L]\prod_{\tau}(1+|\tau\beta|)
                          \left(1+(cH^2)^b\right),}                  \tag{1}
~~~

with $c>0$ absolute. The product uses every embedding, counting both members of complex pairs. For Salem $\theta$ the final factor can be replaced by

~~~math
                           (1+c' H^3)^b                               \tag{2}
~~~

with another absolute $c'>0$. This is useful even when $b H^2$ is too small to absorb a bounded error in the [stronger asymptotic exponent](the-volume-lost-at-the-neutral-boundary-of-binary-sums.md#the-bounded-loss-for-salem-numbers).

In particular in the [prime coefficient formula (1)](the-limit-of-each-two-row-coefficient-and-its-abel-mean.md#the-prime-coefficients), take $\beta=\alpha$ and $\theta=\alpha^Q$. For each lift with $b>0$ its coefficient is strictly below $`([L+\alpha L:L]\prod_\tau(1+|\tau\alpha|))^{-1}`$, with the correction specified in (1).

## A volume inequality by slicing

For any compact set $E$ in a product of Euclidean spaces of dimensions $`k_i`$, let $D$ act by a similarity of ratio $`\lambda_i>0`$ on each block. Then

~~~math
                |E+DE|\ \ge\ |E|\prod_i(1+\lambda_i)^{k_i}.          \tag{3}
~~~

The one-block case is Brunn–Minkowski. For the last block let $f(x)$ be the volume of the fiber of $E$ over the preceding blocks, and $g(x)$ the corresponding function for $E+DE$. Their positive closed superlevel sets are compact by compactness and upper semicontinuity of the fiber volumes. Indeed nearby fibers are eventually contained in any open neighborhood of the limiting fiber. For $t>0$ put $`U_t=\{f\ge t\}`$. Applying Brunn–Minkowski within the last block gives

~~~math
      \{g\ge (1+\lambda_{\rm last})^{k_{\rm last}}t\}
                                  \supset U_t + D_{\rm prev} U_t .
~~~

Use induction on the right and integrate in $t$ to prove (3).

## Two neutral bodies

Use the coordinates of the volume theorem with ordinary real and imaginary parts on each neutral plane. Let $K$ be the visible body for binary digits, and $K'$ the body for $`\{0,1\}+\{0,\beta\}`$. Write $R$ for the neutral rotation and $U$ for a random vector distributed as $g\mathbf1$ with $g$ Haar on the closure of the powers of $R$. Define $J$ by its support function

~~~math
                    h_J(v)=\tfrac12\mathbb E|\langle v,U\rangle|.
~~~

This is the limiting convex hull of **all** normalized neutral readings. Indeed the centered support functions converge by geometric summation on characters followed by uniform approximation and equicontinuity on the sphere. The centers tend to zero since no neutral conjugate is one. Moreover every point of $J$ can be approximated by actual normalized readings at all large lengths. First approximate in the finite convex hull, then round each coefficient to a bit independently with its prescribed mean. The expected squared error is at most $b/(8n)$.

Consequently $K\subseteq J$. In the neutral space use $\beta$ also for the block multiplication. We have

~~~math
                     K'\supset K+\beta J,\qquad K'\supset J+\beta K.
                                                                         \tag{4}
~~~

Indeed at every length in a visible subsequence for a first-row target choose a single second word approximating the desired point of $J$. At the contracting endpoint the original union of cylinders translates by the reading of that word times $`\beta_-`$, with no volume loss, since the new tail attractor contains the original one. For the second inclusion multiply the visible union by $`\beta_-`$ and translate. The resulting volume is multiplied by a fixed positive factor. This proves the two claims by the definition of visibility.

For the ordinary binary reading, if $w\in K$, every direction $v$ and every $\lambda>0$ satisfy

~~~math
  \langle v,w\rangle\le h_J(v)+
       \frac{\mathbb E\ln(1+e^{-\lambda|\langle v,U\rangle|})-H}
            {\lambda}.                                                \tag{5}
~~~

A positive volume of contracting cylinders requires at least a constant times $e^{nH}$ words, since each cylinder has volume $`e^{-nH}|E_-|`$. For words within $\epsilon$ of $w$ in normalized displacement, bound the count by the product of the digit exponential moments times $`\exp(-n\lambda(\langle v,w\rangle-\epsilon\|v\|))`$. The log product divided by $n$ tends to $\mathbb E\ln(1+e^{\lambda\langle v,U\rangle})$. Use the zero mean of the scalar projection and let $\epsilon$ decrease to zero to obtain (5). In particular $H\le\ln2$.

Take a unit direction supported on any one neutral plane. Its scalar projection has the law of $\cos t$ for $t$ uniform on the circle, since the conjugate cannot be a root of unity. The probability of absolute value at most $u$ is at most $u$ for $0\le u\le1$ by convexity of $\arcsin$. Thus the expectation in (5) is at most $1/\lambda$, by $\ln(1+x)\le x$ and integration of the distribution function. At $\lambda=2/H$ this gives

~~~math
                  h_K(v)\le h_J(v)-H^2/4,\qquad h_J(v)=1/\pi .         \tag{6}
~~~

## The extra volume

Write $V=K+\beta K$. In the chosen direction let $a$ be the modulus of the multiplier on its plane. By (4) and (6), $K'$ contains $V$ and has a point $q$ with

~~~math
          \langle v,q\rangle-h_V(v)\ge \max(1,a)H^2/4 .
~~~

Indeed the two available support increases are at least $H^2/4$ and $aH^2/4$. The width of $V$ in that direction is at most $2(1+a)/\pi$. Hence for $t=H^2/32$ the set $(1-t)q+tV$ lies strictly beyond the supporting hyperplane of $V$ and is in $K'$ by convexity. This proves $`|K'|\ge(1+t^b)|V|`$.

Apply (3) to $V$ and to the two endpoint sums, which are exactly $`E_\pm+\beta_\pm E_\pm`$ by independent choice of the two rows. In the ratio of the constants in the volume theorem the quotient of covolumes gives $[L+\beta L:L]$. This proves (1).

## Independent neutral phases

For a Salem number the neutral phases are independent and uniform by the [Galois argument](the-volume-lost-at-the-neutral-boundary-of-binary-sums.md#the-bounded-loss-for-salem-numbers). For any unit direction write $`X=\langle v,U\rangle=\sum_i r_i\cos t_i`$ with independent uniform phases and $`\sum_i r_i^2=1`$. We claim

~~~math
                   \Pr(|X|\le u)\ll\sqrt u\qquad (0\lt u\le1).          \tag{7}
~~~

Write $\psi(s)=\mathbb E e^{\mathrm i s\cos t}$. For some absolute $a>0$,

~~~math
                    |\psi(s)|\le(1+a s^2)^{-1/4}.
~~~

Indeed $\psi(s)=1-s^2/4+O(s^4)$ near zero and $`|\psi(s)|<1`$ for nonzero $s$. For $`|s|\ge2`$, remove intervals of radius $`|s|^{-1/2}`$ around the stationary points $0,\pi$ on the circle. On each remaining arc split at extrema of the sine, and integrate by parts with derivative $-\mathrm i s\sin t$. Both the boundary terms and the total variation of $1/(s\sin t)$ there are $`O(|s|^{-1/2})`$. This proves the bound for a sufficiently small $a$ by compactness in the intermediate range.

Independence gives

~~~math
   |\mathbb E e^{\mathrm i sX}|\le\prod_i(1+a s^2 r_i^2)^{-1/4}
                                     \le(1+a s^2)^{-1/4}.
~~~

Use the nonnegative kernel $`\int_{-1}^1(1-|t|)e^{\mathrm i t x}\,dt=(\sin(x/2)/(x/2))^2`$, bounded below by an absolute positive constant for $`|x|\le1`$. Applying it at $x=X/u$ bounds the probability in (7) by a constant times $`u\int_0^{1/u}(1+a s^2)^{-1/4}\,ds\ll\sqrt u`$.

It follows that the expectation in (5) is at most $C/\sqrt\lambda$. Taking $\lambda=(2C/H)^2$ gives $`h_J(v)-h_K(v)\gg H^3`$ in every unit direction. Since $`h_K(v)\le h_J(v)\le1`$ by the second moment, $`J\supset (1+c_0 H^3)K`$ for some absolute $`c_0>0`$. Average the two sets in (4) by Minkowski addition and divide by two. Convexity gives $`K'\supset(1+c_0H^3/2)V`$. This proves (2).

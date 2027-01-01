# Gauss–Legendre on [0, 1]
function gauss(n)
    x, w = zeros(n), zeros(n)
    for k in 1:n
        t = cos(pi * (k - 0.25) / (n + 0.5))
        d = 1.0
        for _ in 1:50
            a, b = 1.0, t
            for j in 2:n
                a, b = b, ((2j - 1) * t * b - (j - 1) * a) / j
            end
            d = n * (t * b - a) / (t^2 - 1)
            t -= b / d
        end
        x[k], w[k] = (1 + t) / 2, 1 / ((1 - t^2) * d^2)
    end
    return x, w
end

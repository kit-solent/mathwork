""" A modified ceil function with the convention
that ceil(n)=n+1 for integer n.
"""
function ceil2(x)
    if isinteger(x)
        return x+1
    else
        return ceil(x)
    end
end

""" Uses the given rational number p/q to generate a Farey
word from the two given 2x2 matrices X and Y and their inverses
x and y. The return value is another 2x2 matrix.
"""
function farey_word_from_rational(p, q; X = X, Y = Y, x = x, y = y)
    word = Zz[1 0; 0 1] # start with I2

    for k in 1:2*q
        expon = ceil2((p/q)*k)

        # odd k is a Y/y component
        if isodd(k)
            if isodd(expon)
                # odd exponent gives -1, i.e. the inverse
                # don't use *= as this could multiply on the left
                word = word*y
            else
                word = word*Y
            end
        # even k is a X/x component
        else
            if isodd(1+expon)
                word = word*x
            else
                word = word*X
            end
        end
    end

    return word
end

""" Given a rational number p/q constructs the Farey word
and solves trace = +- 2 to get Riley boundary points
"""
function riley_points_from_rational(p, q)
    word = farey_word_from_rational(p, q)

    return roots(map_coefficients(CC, tr(word) + 2))
end

""" Returns a vector of all unique non-negative rational
numbers with denominator less than or equal to den.
"""
function farey_sequence(den_limit)
    rationals = [(0,1)]

    for den in 1:den_limit
        for num in 1:den
            if gcd(num, den) == 1
                push!(rationals, (num, den))
            end
        end
    end

    return rationals
end

function list_riley_points(den_limit)
    points = []

    farey = farey_sequence(den_limit)
    println("generated farey sequence of $(length(farey)) rationals")

    i = 1
    for rational in farey
        print("\rworking on rational $i")
        i += 1
        append!(points, riley_points_from_rational(rational[1], rational[2]))
    end
    println()

    return unique(points)
end
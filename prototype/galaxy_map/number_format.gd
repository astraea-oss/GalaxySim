extends RefCounted
## Significant-figure formatting (GDScript's % operator has no %g).

const SUPERSCRIPT := {"0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴", "5": "⁵", "6": "⁶", "7": "⁷",
		"8": "⁸", "9": "⁹", "-": "⁻"}


static func sig(value: Variant, digits: int = 3) -> String:
	if value == null:
		return "unknown"
	var number := float(value)
	if number == 0.0 or not is_finite(number):
		return str(number)
	var exponent := floori(log(absf(number)) / log(10.0) + 1e-9)
	if exponent < -3 or exponent >= 6:
		var mantissa := number / pow(10.0, exponent)
		var power := ""
		for character in str(exponent):
			power += SUPERSCRIPT[character]
		return "%s×10%s" % [String.num(mantissa, digits - 1), power]
	return String.num(number, maxi(0, digits - 1 - exponent))

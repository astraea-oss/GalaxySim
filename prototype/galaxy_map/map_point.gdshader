shader_type spatial;
render_mode unshaded, cull_disabled, shadows_disabled;

uniform float diameter_pc = 1.0;
varying vec4 point_color;

void vertex() {
	point_color = COLOR;
	vec4 centre = MODELVIEW_MATRIX * vec4(0.0, 0.0, 0.0, 1.0);
	float instance_scale = length(MODEL_MATRIX[0].xyz);
	vec2 offset = VERTEX.xy * diameter_pc * instance_scale;
	POSITION = PROJECTION_MATRIX * (centre + vec4(offset, 0.0, 0.0));
}

void fragment() {
	float radial = 2.0 * length(UV - vec2(0.5));
	if (radial > 1.0) {
		discard;
	}
	ALBEDO = point_color.rgb * mix(1.0, 0.65, radial);
}

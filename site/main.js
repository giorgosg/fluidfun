// SPDX-License-Identifier: MIT
// Runs and draws the page's two demos. demo.c holds the worlds; only the demo most in view is stepped.
import createDemo from './demo.js';

const LETTERS = -1;
const KEEP_CONTROL = -1e9;
const STEP = 1 / 60;
const DRAG = 1; // pointer_drag in demo.c

// Liquids by index, as red, green, blue. `scene` is a LabSceneType of benchmark/fluid/scene.h without its lab_, and `view`
// the part of the world to fit in: left, bottom, right, top. build.sh reads the names from here, so keep one to a line.
const WATER = [0.12, 0.55, 0.74], AMBER = [0.93, 0.62, 0.16], ROSE = [0.82, 0.27, 0.33], SAND = [0.90, 0.74, 0.46];
const SCENES = [
	{ scene: 'soak', view: [-4.9, -1, 4.9, 3.6], colors: [SAND, WATER], text: 'Dry sand in two moulds, and a little water for one. When the moulds open, the damp heap stands and the dry one runs. More water brings the damp one down too. Press in the air to pour your own.' },
	{ scene: 'layers', view: [-6, -0.5, 6, 8], colors: [WATER, AMBER, ROSE], text: 'Stacked the wrong way up, they sort themselves by density. Let them pull on each other and they mix.' },
	{ scene: 'vat', view: [-3, -0.85, 3, 4.4], colors: [AMBER], text: 'Honey thick enough to pour as one thread, which folds over itself where it lands.' },
	{ scene: 'jelly', view: [-6, -0.4, 6, 6.4], colors: [[0.80, 0.30, 0.45], [0.90, 0.74, 0.48]], text: 'Springs between particles. The jelly pulls back to its shape, and the dough keeps the dent.' },
	{ scene: 'slime', view: [-3.8, -0.3, 3.8, 4], colors: [[0.36, 0.68, 0.27]], text: 'Thick and sticky, and in no hurry to reach the bottom.' },
	{ scene: 'sand', view: [-8.3, -0.5, 8.3, 8], colors: [SAND], text: 'Sand pours into a heap and holds its slope. Light crates rest on it and heavy ones dig in. Lower its friction angle and it runs like water.' },
	{ scene: 'tank', view: [-12.8, -0.5, 12.8, 12], colors: [WATER], text: 'The classic dam break, with five crates from light to heavy.' },
	{ scene: 'blade', view: [-5.5, -0.5, 5.5, 8.3], colors: [WATER], text: 'A blade thinner than a particle, spinning fast. The water goes round with it rather than through it.' },
	{ scene: 'wheel', view: [-10, -2.6, 16, 12], colors: [WATER], text: 'Falling water turns a wheel on a joint. A drain feeds it back to the top.' },
	{ scene: 'lava', view: [-3.5, -0.5, 3.5, 9], colors: [WATER, AMBER, ROSE], text: 'Two waxes trade densities every few seconds, so one sinks as the other rises.' },
	{ scene: 'damp', view: [-7.3, -0.5, 7.3, 4.6], colors: [[0.72, 0.54, 0.31]], text: 'Damp sand stands as walls and towers over a gate, until a ball comes along. The press leaves its print in the bed.' },
	{ scene: 'sprinkler', view: [-5.8, -0.5, 5.8, 6.2], colors: [WATER], text: 'Two emitters ride a spinning arm, and the water leaves with the arm’s own speed.' },
	{ scene: 'mercury', view: [-3.8, -0.3, 3.8, 3.9], colors: [[0.55, 0.60, 0.65]], text: 'Mercury is 13.6 times as dense as water. Blocks of iron, brass and lead float high on it. Gold is heavier still, and sinks in.' },
	{ scene: 'basin', view: [-3, -0.5, 4.5, 5.2], colors: [WATER], text: 'A tap fills a basin until it spills over, a fan blows the stream aside, and a drain takes the rest.' },
];

const SKY = [0.906, 0.945, 0.937], DEEP = [0.043, 0.188, 0.271];
const INK = '#12303f', CRATE = '#f3a83b', CRATE_EDGE = '#b8711a', DRIVEN = '#5d7683';

const reduceMotion = matchMedia('(prefers-reduced-motion: reduce)');

// ---- Drawing ----

const BLOB_VERTEX = `#version 300 es
layout(location = 0) in vec2 corner;
layout(location = 1) in vec4 particle;
layout(location = 2) in vec2 look; // speed, shade
uniform vec4 view;
uniform vec3 colors[3];
out vec2 offset;
out vec3 color;
void main() {
	offset = corner;
	color = look.y * mix(colors[int(particle.w) % 3], vec3(1.0), 0.45 * clamp(look.x / 9.0, 0.0, 1.0));
	vec2 p = particle.xy + 1.3 * particle.z * corner;
	gl_Position = vec4(2.0 * (p - view.xy) / (view.zw - view.xy) - 1.0, 0.0, 1.0);
}`;

const BLOB_FRAGMENT = `#version 300 es
precision highp float;
in vec2 offset;
in vec3 color;
out vec4 result;
void main() {
	float w = max(0.0, 1.0 - dot(offset, offset));
	w *= w;
	result = vec4(color * w, w);
}`;

const SURFACE_VERTEX = `#version 300 es
layout(location = 0) in vec2 corner;
out vec2 at;
void main() {
	at = 0.5 * corner + 0.5;
	gl_Position = vec4(corner, 0.0, 1.0);
}`;

// Cuts the summed blobs off at a level, with a light line along the surface
const SURFACE_FRAGMENT = `#version 300 es
precision highp float;
in vec2 at;
uniform sampler2D field;
uniform vec3 sky, deep;
uniform float depth;
out vec4 result;
void main() {
	vec4 f = texture(field, at);
	float edge = max(fwidth(f.a), 0.02);
	float inside = smoothstep(0.5 - edge, 0.5 + edge, f.a);
	// The deep pool's coarse particles leave gaps along its floor
	inside = max(inside, depth * step(at.y, 0.01));
	vec3 color = f.rgb / max(f.a, 0.001);
	color = mix(color, vec3(1.0), 0.35 * (1.0 - smoothstep(0.5, 1.0, f.a)));
	color = mix(color, deep, depth * smoothstep(0.34, 0.0, at.y));
	result = vec4(mix(sky, color, inside), 1.0);
}`;

function makeProgram(gl, vertex, fragment) {
	const program = gl.createProgram();
	for (const [type, source] of [[gl.VERTEX_SHADER, vertex], [gl.FRAGMENT_SHADER, fragment]]) {
		const shader = gl.createShader(type);
		gl.shaderSource(shader, source);
		gl.compileShader(shader);
		gl.attachShader(program, shader);
	}
	gl.linkProgram(program);
	if (!gl.getProgramParameter(program, gl.LINK_STATUS)) {
		throw new Error(gl.getProgramInfoLog(program) || 'shader failed');
	}
	const uniforms = {};
	for (const name of ['view', 'colors', 'field', 'sky', 'deep', 'depth']) {
		uniforms[name] = gl.getUniformLocation(program, name);
	}
	return { program, uniforms };
}

// The liquid as one surface. Null where the browser cannot add up blobs in a float texture; circles are drawn then.
function makeSurface(canvas) {
	const gl = canvas.getContext('webgl2', { alpha: false, antialias: false });
	if (!gl || !(gl.getExtension('EXT_color_buffer_float') || gl.getExtension('EXT_color_buffer_half_float'))) {
		return null;
	}
	const blob = makeProgram(gl, BLOB_VERTEX, BLOB_FRAGMENT);
	const surface = makeProgram(gl, SURFACE_VERTEX, SURFACE_FRAGMENT);

	const quad = gl.createBuffer();
	gl.bindBuffer(gl.ARRAY_BUFFER, quad);
	gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 1, -1, -1, 1, 1, 1]), gl.STATIC_DRAW);
	const particles = gl.createBuffer();

	const blobArray = gl.createVertexArray();
	gl.bindVertexArray(blobArray);
	gl.enableVertexAttribArray(0);
	gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0);
	gl.bindBuffer(gl.ARRAY_BUFFER, particles);
	gl.enableVertexAttribArray(1);
	gl.vertexAttribPointer(1, 4, gl.FLOAT, false, 24, 0);
	gl.vertexAttribDivisor(1, 1);
	gl.enableVertexAttribArray(2);
	gl.vertexAttribPointer(2, 2, gl.FLOAT, false, 24, 16);
	gl.vertexAttribDivisor(2, 1);

	const surfaceArray = gl.createVertexArray();
	gl.bindVertexArray(surfaceArray);
	gl.bindBuffer(gl.ARRAY_BUFFER, quad);
	gl.enableVertexAttribArray(0);
	gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0);

	const texture = gl.createTexture();
	const target = gl.createFramebuffer();
	let width = 0, height = 0;

	return function draw(data, count, view, colors, depth) {
		// Half the canvas's resolution is enough for something this smooth
		const w = Math.max(1, canvas.width >> 1), h = Math.max(1, canvas.height >> 1);
		if (w !== width || h !== height) {
			width = w;
			height = h;
			gl.bindTexture(gl.TEXTURE_2D, texture);
			gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA16F, w, h, 0, gl.RGBA, gl.HALF_FLOAT, null);
			for (const [name, value] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR],
				[gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE]]) {
				gl.texParameteri(gl.TEXTURE_2D, name, value);
			}
			gl.bindFramebuffer(gl.FRAMEBUFFER, target);
			gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, texture, 0);
		}

		gl.bindFramebuffer(gl.FRAMEBUFFER, target);
		gl.viewport(0, 0, w, h);
		gl.clearColor(0, 0, 0, 0);
		gl.clear(gl.COLOR_BUFFER_BIT);
		gl.enable(gl.BLEND);
		gl.blendFunc(gl.ONE, gl.ONE);
		gl.useProgram(blob.program);
		gl.uniform4fv(blob.uniforms.view, view);
		const tints = [0, 1, 2].flatMap((i) => colors[i % colors.length]);
		gl.uniform3fv(blob.uniforms.colors, tints);
		gl.bindVertexArray(blobArray);
		gl.bindBuffer(gl.ARRAY_BUFFER, particles);
		gl.bufferData(gl.ARRAY_BUFFER, data, gl.DYNAMIC_DRAW);
		gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, count);

		gl.bindFramebuffer(gl.FRAMEBUFFER, null);
		gl.viewport(0, 0, canvas.width, canvas.height);
		gl.disable(gl.BLEND);
		gl.useProgram(surface.program);
		gl.bindTexture(gl.TEXTURE_2D, texture);
		gl.uniform1i(surface.uniforms.field, 0);
		gl.uniform3fv(surface.uniforms.sky, SKY);
		gl.uniform3fv(surface.uniforms.deep, DEEP);
		gl.uniform1f(surface.uniforms.depth, depth);
		gl.bindVertexArray(surfaceArray);
		gl.drawArrays(gl.TRIANGLE_STRIP, 0, 4);
	};
}

const css = (c) => `rgb(${c.map((v) => Math.round(255 * v)).join(' ')})`;

function drawCircles(context, data, count, scale, view, height, colors) {
	for (let i = 0; i < count; ++i) {
		const at = 6 * i;
		context.fillStyle = css(colors[data[at + 3] % colors.length].map((v) => Math.min(1, v * data[at + 5])));
		context.beginPath();
		context.arc((data[at] - view[0]) * scale, height - (data[at + 1] - view[1]) * scale, 0.6 * data[at + 2] * scale, 0, 7);
		context.fill();
	}
}

// Bodies, from demo_shapes: type, letter, closed, radius, point count, points
function drawShapes(context, data, scale, view, height, letters) {
	const X = (x) => (x - view[0]) * scale, Y = (y) => height - (y - view[1]) * scale;
	context.lineJoin = context.lineCap = 'round';
	// Fixed shapes last, over what moves into them
	for (const fixed of [false, true]) for (let i = 0; i < data.length;) {
		const [type, letter, closed, radius, count] = data.subarray(i, i + 5);
		const p = data.subarray(i + 5, i + 5 + 2 * count);
		i += 5 + 2 * count;

		// The lettered pool's walls are the page's own edges
		if ((type === 0) !== fixed || (letters && type === 0)) {
			continue;
		}
		const color = type === 2 ? CRATE : type === 1 ? DRIVEN : INK;
		context.beginPath();
		if (count === 1) {
			context.arc(X(p[0]), Y(p[1]), radius * scale, 0, 7);
			context.fillStyle = color;
			context.fill();
			continue;
		}
		context.moveTo(X(p[0]), Y(p[1]));
		for (let j = 1; j < count; ++j) {
			context.lineTo(X(p[2 * j]), Y(p[2 * j + 1]));
		}
		if (!closed) {
			context.strokeStyle = color;
			context.lineWidth = Math.max(2, 2 * radius * scale);
			context.stroke();
			continue;
		}
		context.closePath();
		context.fillStyle = context.strokeStyle = color;
		context.lineWidth = Math.max(0.5, 2 * radius * scale);
		context.fill();
		context.stroke();

		if (letter > 0 && letters) {
			const x = (p[0] + p[4]) / 2, y = (p[1] + p[5]) / 2;
			const side = Math.hypot(p[2] - p[0], p[3] - p[1]) * scale;
			context.save();
			context.translate(X(x), Y(y));
			context.rotate(-Math.atan2(p[3] - p[1], p[2] - p[0]));
			context.lineWidth = 0.06 * side;
			context.strokeStyle = CRATE_EDGE;
			context.strokeRect(-0.41 * side, -0.41 * side, 0.82 * side, 0.82 * side);
			context.fillStyle = INK;
			context.font = `800 ${0.74 * side}px Rubik, sans-serif`;
			context.textAlign = 'center';
			context.textBaseline = 'alphabetic';
			context.fillText(letters[letter - 1], 0, 0.25 * side);
			context.restore();
		}
	}
}

// ---- Demos ----

class Demo {
	constructor(module, slot, root, options) {
		this.module = module;
		this.slot = slot;
		this.root = root;
		this.options = options;
		this.liquid = root.querySelector('.liquid');
		this.shapes = root.querySelector('.shapes');
		this.context = this.shapes.getContext('2d');
		try {
			this.surface = makeSurface(this.liquid);
		} catch (error) {
			console.warn(error);
			this.surface = null;
		}
		this.paused = reduceMotion.matches;
		this.visible = 0;
		this.time = 0;
		this.cost = 0;
		this.control = KEEP_CONTROL;
		this.letters = '';
		this.listen();
		new ResizeObserver(() => this.resize()).observe(root);
	}

	open(scene, colors, control = KEEP_CONTROL) {
		this.scene = scene;
		this.colors = colors;
		this.control = control;
		this.aspect = this.root.clientWidth / this.root.clientHeight;
		this.module._demo_open(this.slot, scene, this.aspect, this.letters.length, control);
		if (this.box) {
			this.module._demo_set_view(this.slot, ...this.box, this.aspect);
		}
		this.time = 0;
		this.cost = 0;
		// With motion turned down the scene still shows its liquid settled rather than hanging in the air
		for (let i = 0; this.paused && i < (this.settleSteps || 90); ++i) {
			this.module._demo_step(this.slot);
		}
		this.draw();
	}

	resize() {
		const scale = Math.min(devicePixelRatio || 1, 2);
		const width = Math.round(this.root.clientWidth * scale), height = Math.round(this.root.clientHeight * scale);
		if (!width || !height) {
			return;
		}
		if (this.shapes.width !== width || this.shapes.height !== height) {
			for (const canvas of [this.liquid, this.shapes]) {
				canvas.width = width;
				canvas.height = height;
			}
		}
		const aspect = width / height;
		// A phone's address bar sliding away changes the height a little; only a real change builds the pool again
		if (this.aspect === undefined || Math.abs(aspect / this.aspect - 1) > 0.15) {
			if (this.scene !== undefined) {
				this.open(this.scene, this.colors, this.control);
			}
		} else {
			this.draw();
		}
	}

	frame(elapsed) {
		if (this.paused) {
			return;
		}
		// Where a step takes most of a frame, run slow rather than pile up steps
		const most = this.cost > 7 ? 1 : 2;
		this.time = Math.min(this.time + elapsed, most * STEP + 0.002);
		let stepped = false;
		while (this.time >= STEP - 0.002) {
			const cost = this.module._demo_step(this.slot);
			this.cost += (cost - this.cost) * (this.cost ? 0.05 : 1);
			this.time = Math.max(0, this.time - STEP);
			stepped = true;
		}
		if (stepped) {
			this.draw();
		}
	}

	view() {
		const at = this.module._demo_view(this.slot) >> 2;
		return this.module.HEAPF32.slice(at, at + 4);
	}

	draw() {
		const { module, slot, shapes, context } = this;
		if (this.scene === undefined || !shapes.width) {
			return;
		}
		const count = this.count = module._demo_particles(slot);
		const view = this.view();
		const at = module._demo_particle_data() >> 2;
		const particles = module.HEAPF32.subarray(at, at + 6 * count);
		const scale = shapes.width / (view[2] - view[0]);
		context.clearRect(0, 0, shapes.width, shapes.height);
		if (this.surface) {
			this.surface(particles, count, view, this.colors, this.options.depth || 0);
		} else {
			drawCircles(context, particles, count, scale, view, shapes.height, this.colors);
		}
		const floats = module._demo_shapes(slot);
		const start = module._demo_shape_data() >> 2;
		drawShapes(context, module.HEAPF32.subarray(start, start + floats), scale, view, shapes.height, this.letters);
	}

	listen() {
		const canvas = this.shapes;
		const world = (event) => {
			const box = canvas.getBoundingClientRect(), view = this.view();
			return [view[0] + (event.clientX - box.left) / box.width * (view[2] - view[0]),
				view[3] - (event.clientY - box.top) / box.height * (view[3] - view[1])];
		};
		canvas.addEventListener('pointerdown', (event) => {
			if (event.button !== 0 || this.scene === undefined || this.paused) {
				return;
			}
			canvas.setPointerCapture(event.pointerId);
			this.held = event.pointerId;
			this.dragging = this.module._demo_pointer_down(this.slot, ...world(event)) === DRAG;
		});
		// A finger on a body moves the body. Anywhere else, up and down still scrolls the page.
		canvas.addEventListener('touchstart', (event) => {
			if (this.held !== undefined && this.dragging) {
				event.preventDefault();
			}
		}, { passive: false });
		canvas.addEventListener('pointermove', (event) => {
			if (event.pointerId === this.held) {
				this.module._demo_pointer_move(this.slot, ...world(event));
			}
		});
		for (const name of ['pointerup', 'pointercancel', 'lostpointercapture']) {
			canvas.addEventListener(name, (event) => {
				if (event.pointerId === this.held) {
					this.held = undefined;
					this.module._demo_pointer_up(this.slot);
				}
			});
		}
	}
}

function bindButtons(demo, controls) {
	const pause = controls.querySelector('.pause');
	const show = () => { pause.textContent = demo.paused ? 'Play' : 'Pause'; };
	pause.addEventListener('click', () => {
		demo.paused = !demo.paused;
		show();
	});
	controls.querySelector('.again').addEventListener('click', () => demo.open(demo.scene, demo.colors, demo.control));
	show();
}

async function start() {
	const module = await createDemo();
	await document.fonts.load('800 40px Rubik').catch(() => {});

	const hero = document.querySelector('#hero-demo');
	const pool = new Demo(module, 0, hero, { depth: 1 });
	pool.letters = 'fluidfun';
	pool.settleSteps = 240;
	pool.open(LETTERS, [WATER]);
	bindButtons(pool, document.querySelector('#hero-controls'));

	const stage = new Demo(module, 1, document.querySelector('#stage-demo'), {});
	const list = document.querySelector('#scenes'), text = document.querySelector('#scene-text');
	const slider = document.querySelector('#control'), label = document.querySelector('#control-label');
	// Where each scene is in demo.c's list, by name
	const places = new Map();
	for (let i = 0, key; (key = module._demo_scene_key(i)) !== 0; ++i) {
		places.set(module.UTF8ToString(key), i);
	}
	const choose = (index) => {
		const choice = SCENES[index];
		for (const [i, button] of [...list.children].entries()) {
			button.setAttribute('aria-pressed', String(i === index));
		}
		text.textContent = choice.text;
		stage.box = choice.view;
		stage.open(places.get(choice.scene), choice.colors);
		const name = module._demo_control_label(1);
		label.parentElement.hidden = name === 0;
		if (name !== 0) {
			label.textContent = module.UTF8ToString(name);
			const [value, low, high] = [0, 1, 2].map((i) => module._demo_control(1, i));
			Object.assign(slider, { min: low, max: high, step: (high - low) / 200, value });
		}
	};
	SCENES.forEach((choice, index) => {
		const button = document.createElement('button');
		button.type = 'button';
		button.textContent = module.UTF8ToString(module._demo_scene_name(places.get(choice.scene)));
		button.addEventListener('click', () => choose(index));
		list.append(button);
	});
	slider.addEventListener('input', () => {
		stage.control = Number(slider.value);
		module._demo_set_control(1, stage.control);
		if (module._demo_control_rebuilds(1)) {
			stage.open(stage.scene, stage.colors, stage.control);
		}
	});
	choose(0);
	bindButtons(stage, document.querySelector('#stage-controls'));
	document.body.classList.add('running');

	const demos = [pool, stage];
	const observer = new IntersectionObserver((entries) => {
		for (const entry of entries) {
			demos.find((demo) => demo.root === entry.target).visible = entry.intersectionRect.height;
		}
	}, { threshold: Array.from({ length: 21 }, (_, i) => i / 20) });
	demos.forEach((demo) => observer.observe(demo.root));

	const stats = document.querySelector('#stats');
	let last = performance.now(), nextStats = 0;
	const frame = (now) => {
		const elapsed = Math.min((now - last) / 1000, 0.1);
		last = now;
		const active = pool.visible > stage.visible ? pool : stage.visible > 0 ? stage : null;
		if (active) {
			active.frame(elapsed);
		}
		if (active === stage && now > nextStats) {
			nextStats = now + 500;
			stats.textContent = `${stage.count.toLocaleString('en')} particles, ${stage.cost.toFixed(1)} ms a step on one thread`;
		}
		requestAnimationFrame(frame);
	};
	requestAnimationFrame(frame);
	window.fluidDemos = demos;
}

start().catch((error) => {
	console.error(error);
	document.body.classList.add('no-demo');
});

// Who I am, in a few lines. The rest of the home page is in cv.ts.
// The intro is the "About" section: paragraphs, then the main topics, then more paragraphs.
export const profile = {
	name: 'Youngsoo Yang',
	role: 'M.S. student in Computational Science and Engineering at Yonsei University.',
	intro: {
		before: [
			'I am an M.S. student in Computational Science and Engineering at Yonsei University. I am a member of the Applied Mathematics and Computing (AMC) Lab, and my advisor is Prof. Eunjung Lee.',
			'I am interested in scientific machine learning (SciML), or AI for science. I want neural networks to solve real engineering problems fast and reliably. My main topics are:',
		],
		topics: [
			{
				name: 'Physics-informed neural networks.',
				text: 'These networks learn from the equations of physics, not from labeled data. I study ways to make them more accurate and faster.',
			},
			{
				name: 'Neural operators.',
				text: 'These models learn the solution of a PDE for many inputs at once. So one trained model can replace many runs of a slow solver.',
			},
		],
		after: [
			'I want to connect these methods to real industry. Semiconductors, defense, and simulation for games all need fast and accurate physics. I hope my work can help there.',
			'My background is in data science and mathematics.',
		],
	},
	interests: [
		{ name: 'Physics-Informed Neural Networks (PINNs)' },
		{ name: 'Neural Operators' },
		{ name: 'Numerical Analysis' },
	],
};

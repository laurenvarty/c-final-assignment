# Final assignment PHY2027

## About
The aim of this final assignment was to use all of the knowledge built of the programming language of c to simulate a predator prey model, a well-known mathematical descriptor of the relationship between two species populations- a predator species and a prey species.
The equations used were the Lokta-Volterra equations.
Furthering this, within the code the user will be given the option to add a third species to the simulation, for this I chose to make the third species a prey of the initial prey (Primary prey), to clarify if it were a food chain with rabbits for example the new species (z) would be grass, a prey to rabbits (x), a prey to foxes (y). The equations used would have to then be adapted


## Equations and variables used

### dx/dt= αx-βxy {1}
### dy/dt=δxy-γy  {2}

x	Prey population	.............The population of the prey species at any given time

y	Predator population	.........The population of the predator species at any time

α	Prey growth rate ............The natural growth rate of the prey through reproduction

β	Prey death rate	.............The rate at which predators kill the prey

γ	Predator death rate .........The death rate of the predators naturally

δ	Predator growth rate	.......The natural growth rate of the predators 


### dz/dt= σz-θzx {3} 
### dx/dt= μεx-βxy-mx {4} 
### dy/dt=δxy-γy {2}

z	Primary prey population	.....The population of the prey species at any given time

x	intermediate population	.....The population of the intermediate species at any time

y	Top predator population	.....The population of the predator species at any time

σ	Prey growth rate	...........The natural growth rate of the prey through reproduction

θ	Prey death rate	.............The rate at which predators kill the prey

με	Conversion of z to x	.....μ = intake rate of prey  ε = reproduction per intake 

m	Intermediate death rate	.....The natural death rate of the prey through reproduction

β	Intermediate predation	.....The rate at which predators kill the intermediates

γ	Predator death rate	.........The death rate of the predators naturally

δ	Predator growth rate	.......The natural growth rate of the predators 


# Garbage In, Garbage Out

In this wiki page I'll tell you how I _de novo_ assembled the skin transcriptome of _Anolis distichus favillarum_. I tried **many** different assemblers, and many assembly combinations until I got to what I present below. Assembling transcriptomes is not a one size fits all approach. The transcriptome assembly process depends on the study organism, its genome size, its heterozigosity, whether or not it has reference genome, and, importantly, your question. This means that the approach I used might not be the best for you.

Since there is an anole transcriptome (from _A. carolinensis_) available, my first thought was to try to use this transcriptome as a reference. Unfortunately, and unsurprisingly, the proportion of _A. d. favillarum_ reads I was able to align to the _A. carolinensis_ transcriptome was low ( ~ 70%). As a consequence, I decided to _de novo_ assemble the skin transcriptome of _A. d. favillarum_, using the _A. carolinensis_ transcriptome as one of two sources of annotation.

I used cleaned reads from my best sample, i.e. the one with the highest RIN values, for the assembly.
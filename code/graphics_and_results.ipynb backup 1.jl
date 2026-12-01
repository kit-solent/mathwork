{
 "cells": [
  {
   "cell_type": "code",
   "execution_count": 1,
   "id": "6479684e",
   "metadata": {},
   "outputs": [],
   "source": [
    "# imports\n",
    "using StaticArrays\n",
    "using Plots\n",
    "using LinearAlgebra\n",
    "using BenchmarkTools\n",
    "\n",
    "include(\"Base.jl\")\n",
    "using .Base\n",
    "\n",
    "include(\"./BoxCounting.jl\")\n",
    "using .BoxCounting"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 2,
   "id": "a9775901",
   "metadata": {},
   "outputs": [
    {
     "data": {
      "text/plain": [
       "fill_box (generic function with 2 methods)"
      ]
     },
     "metadata": {},
     "output_type": "display_data"
    }
   ],
   "source": [
    "\"\"\" Adds a little transparent box to the existing graph with plot!(...)\n",
    "\"\"\"\n",
    "function fill_box(plot::Plots.Plot, box::Box, red = false)\n",
    "    plot!(\n",
    "        plot, # add to an existing plot\n",
    "        Shape([\n",
    "            (box[1][1], box[1][2]), # bottom left\n",
    "            (box[1][1]+box[2], box[1][2]), # bottom right\n",
    "            (box[1][1]+box[2], box[1][2]+box[2]), # top right\n",
    "            (box[1][1], box[1][2]+box[2]), # top left\n",
    "        ]),\n",
    "        fillalpha = 0.2,\n",
    "        fillcolor = (red ? :red : :green),\n",
    "        linecolor= border ? :black : :transparent, # no border\n",
    "        linewidth = 0.1,\n",
    "        label = \"\" # no legend entry\n",
    "    )\n",
    "end"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 3,
   "id": "359e9498",
   "metadata": {},
   "outputs": [
    {
     "data": {
      "text/plain": [
       "0.5"
      ]
     },
     "metadata": {},
     "output_type": "display_data"
    }
   ],
   "source": [
    "epsilon::Float64 = 0.01 # the side length of the box counting grid cells\n",
    "split_factor::UInt32 = 2 # the factor by which to split side lengths at each step\n",
    "depth::UInt32 = 7 # the depth to which the Koch curve is calculated\n",
    "\n",
    "# graph style stuff\n",
    "graph::Bool = true # should we plot a graph\n",
    "lwidth::Float64 = 0.15 # width of the Koch curve line\n",
    "border::Bool = true # should the approximation boxes show a border\n",
    "dpi::UInt32 = 400 # resolution of the graph\n",
    "\n",
    "full_square::Bool = false # should the full green square show (top half empty)\n",
    "top_line::Float64 = 0.5 # parts of the graph above this can be cut off\n",
    "# NOTE: making top_line=0.3 causes the squares that start below 0.3 but end above\n",
    "# it to push the graph up to 0.5 anyway :("
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 5,
   "id": "5d789bd4",
   "metadata": {},
   "outputs": [
    {
     "ename": "UndefVarError",
     "evalue": "UndefVarError: `generate_snowflake` not defined in `Main`\nHint: It looks like two or more modules export different bindings with this name, resulting in ambiguity. Try explicitly importing it from a particular module, or qualifying the name with the module it should come from.",
     "output_type": "error",
     "traceback": [
      "UndefVarError: `generate_snowflake` not defined in `Main`\n",
      "Hint: It looks like two or more modules export different bindings with this name, resulting in ambiguity. Try explicitly importing it from a particular module, or qualifying the name with the module it should come from.\n",
      "\n",
      "Stacktrace:\n",
      " [1] macro expansion\n",
      "   @ .\\timing.jl:699 [inlined]\n",
      " [2] top-level scope\n",
      "   @ c:\\Users\\nelso\\Desktop\\projects\\mathwork\\code\\jl_notebook_cell_df34fa98e69747e1a8f8a730347b8e2f_W1sZmlsZQ==.jl:0"
     ]
    }
   ],
   "source": [
    "include(\"./KochSnowflake.jl\")\n",
    "using .KochSnowflake\n",
    "\n",
    "koch_stats = @timed generate_snowflake(depth)\n",
    "snowflake = koch_stats.value\n",
    "snowflake_time = koch_stats.time\n",
    "\n",
    "snowflake_line = KochSnowflake.dsegs2points(snowflake)\n",
    "snowflake_segments = KochSnowflake.dsegs2segments(snowflake)\n",
    "\n",
    "# now construct a box that covers the whole snowflake and start chopping it up\n",
    "box::Box = Box((Vec2([-0.01, -0.01]), 1.02))\n",
    "\n",
    "stats = @timed calculate_grid(box, epsilon, split_factor, snowflake_segments)\n",
    "full_boxs, empty_boxs = stats.value\n",
    "grid_time = round(stats.time, digits=2)\n",
    "\n",
    "# the actual epsilon should be smaller than the given one and is just the\n",
    "# box dimension of any full box (but keep the default if no boxes are full)\n",
    "final_epsilon = length(full_boxs) > 0 ? full_boxs[1][2] : epsilon\n",
    "\n",
    "# and draw the results\n",
    "if graph\n",
    "    koch_xs, koch_ys = split_points(snowflake_line)\n",
    "    plt = plot(xs, ys,\n",
    "                linewidth = lwidth,\n",
    "                aspect_ratio=:equal,\n",
    "                grid=false,\n",
    "                dpi=dpi,\n",
    "                title = \"Boxcounting Approximation to the Koch Curve\\nϵ=$final_epsilon, computation took $(grid_time)s\",\n",
    "                titlefontsize = 13,\n",
    "                label = \"Koch Curve\",\n",
    "                fmt = :svg\n",
    "                )\n",
    "\n",
    "    for box in full_boxs\n",
    "        fill_box(plt, box, true)\n",
    "    end\n",
    "\n",
    "    for box in empty_boxs\n",
    "        if box[1][2] < top_line || full_square\n",
    "            fill_box(plt, box, false)\n",
    "        end\n",
    "    end\n",
    "\n",
    "    plt\n",
    "end"
   ]
  }
 ],
 "metadata": {
  "kernelspec": {
   "display_name": "Julia 1.13.4",
   "language": "julia",
   "name": "julia-1.13"
  },
  "language_info": {
   "file_extension": ".jl",
   "mimetype": "application/julia",
   "name": "julia",
   "version": "1.13.4"
  }
 },
 "nbformat": 4,
 "nbformat_minor": 5
}

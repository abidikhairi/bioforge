defmodule BioForgeTest do
  use ExUnit.Case
  doctest BioForge

  test "greets the world" do
    assert BioForge.hello() == :world
  end
end

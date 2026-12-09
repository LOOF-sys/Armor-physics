// 8-bit ripple-carry adder written as a gate-level (structural) netlist with
// edu45 library cells and a full-adder submodule. Exercises the structural reader:
// named and positional connections, buses, hierarchy and assign aliases.
module full_adder (input a, input b, input ci, output s, output co);
  wire p, g, t;
  XOR2_X1 x1 (.A(a), .B(b), .Y(p));
  XOR2_X1 x2 (.A(p), .B(ci), .Y(s));
  AND2_X1 a1 (.A(a), .B(b), .Y(g));
  AND2_X1 a2 (p, ci, t);            // positional: A, B, Y
  OR2_X1  o1 (.A(g), .B(t), .Y(co));
endmodule

module rca8_gates (input clk, input [7:0] a, input [7:0] b, input cin,
                   output [7:0] sum, output cout);
  wire [8:0] c;
  wire [7:0] s;
  assign c[0] = cin;
  full_adder fa0 (.a(a[0]), .b(b[0]), .ci(c[0]), .s(s[0]), .co(c[1]));
  full_adder fa1 (.a(a[1]), .b(b[1]), .ci(c[1]), .s(s[1]), .co(c[2]));
  full_adder fa2 (.a(a[2]), .b(b[2]), .ci(c[2]), .s(s[2]), .co(c[3]));
  full_adder fa3 (.a(a[3]), .b(b[3]), .ci(c[3]), .s(s[3]), .co(c[4]));
  full_adder fa4 (.a(a[4]), .b(b[4]), .ci(c[4]), .s(s[4]), .co(c[5]));
  full_adder fa5 (.a(a[5]), .b(b[5]), .ci(c[5]), .s(s[5]), .co(c[6]));
  full_adder fa6 (.a(a[6]), .b(b[6]), .ci(c[6]), .s(s[6]), .co(c[7]));
  full_adder fa7 (.a(a[7]), .b(b[7]), .ci(c[7]), .s(s[7]), .co(c[8]));
  // registered outputs (DFF cells instantiated directly)
  DFF_X1 r0 (.D(s[0]), .CK(clk), .Q(sum[0]));
  DFF_X1 r1 (.D(s[1]), .CK(clk), .Q(sum[1]));
  DFF_X1 r2 (.D(s[2]), .CK(clk), .Q(sum[2]));
  DFF_X1 r3 (.D(s[3]), .CK(clk), .Q(sum[3]));
  DFF_X1 r4 (.D(s[4]), .CK(clk), .Q(sum[4]));
  DFF_X1 r5 (.D(s[5]), .CK(clk), .Q(sum[5]));
  DFF_X1 r6 (.D(s[6]), .CK(clk), .Q(sum[6]));
  DFF_X1 r7 (.D(s[7]), .CK(clk), .Q(sum[7]));
  DFF_X1 r8 (.D(c[8]), .CK(clk), .Q(cout));
endmodule

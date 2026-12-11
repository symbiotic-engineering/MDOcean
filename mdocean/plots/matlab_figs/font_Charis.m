x = [1 2 3];
y = [1 2 3];
font_path = 'mdocean/plots/non_matlab_figs/mermaid/fonts/CharisSIL-*.ttf';
java_path = char(java.lang.System.getProperty('java.home'))
java_font_path = fullfile(java_path, 'lib', 'fonts')
copyfile(font_path, java_font_path)

fonts_listfonts = listfonts()
fonts_java = java.awt.GraphicsEnvironment.getLocalGraphicsEnvironment().getAvailableFontFamilyNames()

f = figure;
plot(x,y)
xlabel('Q g')
ylabel('y-axis')
set(gca,'FontName','Charis SIL')
drawnow;
gca().FontName
save_fig_with_diagnostic(f, 'test_charis')
rendererinfo
opengl info

exportgraphics(f, 'charis-test-exportgraphics.png', 'Resolution', 150);
exportgraphics(f, 'charis-test-exportgraphics.pdf', 'ContentType', 'vector');
exportgraphics(f, 'charis-test-exportgraphics.pdf', 'ContentType', 'vector');
exportgraphics(f, 'charis.svg', 'ContentType', 'vector');

% Traditional PDF export
print(f, 'charis-print.pdf', '-dpdf', '-painters');

% Traditional OpenGL PDF export
print(f, 'charis-opengl.pdf', '-dpdf', '-opengl');

get(groot, 'DefaultFigureRenderer')
disp("test_charis.m complete")
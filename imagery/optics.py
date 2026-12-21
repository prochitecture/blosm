def horizontal_focal(data, width, height):
    """Blender focal length in units of upright image width, or None without a fit."""
    fit = data.sensor_fit
    if fit == 'HORIZONTAL':
        return data.lens / data.sensor_width
    if not width or not height:
        return None
    if fit == 'VERTICAL':
        return data.lens / data.sensor_height * height/width
    return data.lens / data.sensor_width * max(width, height)/width
